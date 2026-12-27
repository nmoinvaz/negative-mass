#!/usr/bin/env python3
"""The 126 kappa-curve ends of #183: classification by #185's desingularized flow, and the continuation below the crossing. (issue #203)

kappa = F^2 - eta^2 - 1, N = a3 F''^3 + a2 F''^2 + a1 F'' + a0 (det_classify.conical_N), a3 = 2 F eta^2 kappa.
  select    the 126 records of #183 (raw I183-rpi5, dump_run_03a, scan --prec dd --mode conserve, kind a3->0) -> conical_kappa_ends_records.json
  classify  per record: offgrid walk (double-double) to eta* + delta, then conical_eta0.py's desingularized flow at 50 digits, two step sizes
  continue  per crossing: the physical ODE below the curve in eta, the root of N nearest to the extrapolated F'', adaptive Dormand-Prince
  controls  planted equations and mutations (see conical_offgrid.md section 12)
Usage: conical_kappa_ends.py [--select=RAWDIR] [--controls] [--mutate=NAME] [--mutations] [--only=a,b] [--records=FILE] [--run=OUT.jsonl] [--range=i:j]
                             [--follower=rank [--rtols=1e-12[,1e-14]] [--stop-cross]] [--no-continue] [--table=OUT.jsonl] [--dump=NAME]
                             [--table-amended=ROWS_OF_RECORD --rows12=ROWS --rows14=ROWS --order-output=FILE]
                             [--crate-pass=A.jsonl,B.jsonl --order=K --start=dz|100 [--crate-mutate=NAME] [--out=FILE]]
Exit 1 if a check fails or a control does not fire. Importing this module has no side effects.
"""
import glob
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CRATE = os.path.join(HERE, "conical_global")
OFFGRID = os.path.join(CRATE, "target", "release", "offgrid")
RECORDS = os.path.join(HERE, "conical_kappa_ends_records.json")
DPS = 50
DPS_CONT = 34
H_FLOW = ("0.02", "0.01")
_CE = None
_CO = None


def eta0():
    """conical_eta0 parses sys.argv at import, so it is imported with a clean argv"""
    global _CE
    if _CE is None:
        argv, sys.argv = sys.argv, [sys.argv[0]]
        sys.path.insert(0, HERE)
        try:
            import conical_eta0 as ce
        finally:
            sys.argv = argv
        _CE = ce
    return _CE


def mp():
    return eta0().mp


def coef_fns():
    global _CO
    if _CO is None:
        _CO = eta0().coef_lambdas()
    return _CO


def run_offgrid(args):
    p = subprocess.run([OFFGRID] + [str(a) for a in args], capture_output=True, text=True, env=dict(os.environ, RAYON_NUM_THREADS="1"))
    if p.returncode != 0:
        raise RuntimeError(f"offgrid {' '.join(map(str, args))} exit {p.returncode}: {p.stderr[-300:]}")
    return json.loads(p.stdout.strip().splitlines()[-1])


# ---------------------------------------------------------------------------------------------------------------
# the 126 records
# ---------------------------------------------------------------------------------------------------------------
def select_records(raw_dir):
    """the records of dump_run_03a whose arguments are exactly `scan --prec dd --mode conserve` (the run of record), on the 818 grid points, with kind a3->0"""
    import importlib.util
    argv, sys.argv = sys.argv, [sys.argv[0]]
    try:
        spec = importlib.util.spec_from_file_location("conical_offgrid", os.path.join(HERE, "conical_offgrid.py"))
        cog = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cog)
    finally:
        sys.argv = argv
    grid = set(cog.grid_full())
    recs = {}
    for f in sorted(glob.glob(os.path.join(raw_dir, "dump_run_03a", "offgrid_*.jsonl"))):
        lines = open(f).read().splitlines()
        toks, sig, i = lines[0].split(), [], 0
        while i < len(toks):
            if toks[i] in ("--fi", "--c"):
                i += 2
                continue
            sig.append(toks[i])
            i += 1
        if " ".join(sig) != "scan --prec dd --mode conserve":
            continue
        for ln in lines[1:]:
            r = json.loads(ln)
            recs[(r["fi"], r["c"][0])] = r
    out = [recs[k] for k in sorted(grid, key=lambda k: (abs(k[0]), k[0], k[1])) if k in recs and recs[k]["kind"] == "a3->0"]
    keep = ("fi", "c", "kind", "xstar", "bar", "l", "resid", "steps", "x_last")
    return {"grid_points": len(grid), "scan_records": len(recs), "records": [{k: r[k] for k in keep} for r in out]}


def load_records(path=RECORDS):
    return json.load(open(path))["records"]


# ---------------------------------------------------------------------------------------------------------------
# the desingularized flow (conical_eta0.kappa_cross, started from the offgrid approach state)
# ---------------------------------------------------------------------------------------------------------------
def flow_to_kappa(co, state, x0, beta_scale, h, dps=DPS, mut=None, tau_max=200, kz_frac="1e-5"):
    """(eta, F, g)' = (a3, g a3, w) in tau, w the escaping root of w^3 + a2 w^2 + a1 a3 w + a0 a3^2, RK4 step h/beta, from the state (F, g, F'') at eta = x0.
    Stops at |kappa| < kz_frac kappa_z once y = g - eta/(2F) has changed sign (kappa_z = |kappa| there), or at |kappa| < 1e-(dps - 10) without a sign change."""
    ce = eta0()
    mpm = ce.mp
    mpm.mp.dps = dps
    f, g, f2 = state
    x = mpm.mpf(x0)
    st = {"w": co[0](f, g, x) * f2}
    sgn = 1 if f > 0 else -1
    hh = mpm.mpf(h) / (2 * mpm.sqrt(beta_scale**2 + 1) * beta_scale**3)

    def rhs(yv):
        a = [cc(yv[1], yv[2], yv[0]) for cc in co]
        w = ce.wroot(a, st["w"], dps)
        if mut == "cross-root":
            w = -a[3] * a[0] / a[2]
        return [sgn * a[0], sgn * yv[2] * a[0], sgn * w], w, a

    y = [x, f, g]
    hist = []
    i = 0
    kz = None
    floor = mpm.mpf(10) ** (-(dps - 10))
    kfrac = mpm.mpf(kz_frac)
    while True:
        k1, w, a = rhs(y)
        kap = y[1] ** 2 - y[0] ** 2 - 1
        yy = y[2] - y[0] / (2 * y[1])
        hist.append((float(i * hh), y[0], y[1], y[2], kap, yy, w / a[0] if a[0] != 0 else mpm.inf))
        if kz is None and len(hist) > 1 and hist[-2][5] * yy < 0:
            lam = (0 - hist[-2][5]) / (yy - hist[-2][5])
            kz = abs(hist[-2][4]) * (abs(kap) / abs(hist[-2][4])) ** lam
        if (kz is not None and abs(kap) < kfrac * kz) or abs(kap) < floor or i * hh > tau_max or (mut and i >= MUT_FLOW_STEPS):
            break
        st["w"] = w
        k2, w2, _ = rhs([y[m] + hh / 2 * k1[m] for m in range(3)])
        st["w"] = w2
        k3, w3, _ = rhs([y[m] + hh / 2 * k2[m] for m in range(3)])
        st["w"] = w3
        k4, w4, _ = rhs([y[m] + hh * k3[m] for m in range(3)])
        y = [y[m] + hh / 6 * (k1[m] + 2 * k2[m] + 2 * k3[m] + k4[m]) for m in range(3)]
        st["w"] = w4
        i += 1
    k1, w, a = rhs(y)
    return {"end": y, "F2": w / a[0], "hist": hist, "a": a, "kz": kz, "n": i}


def summarize_flow(res, dps=DPS):
    """eta_kappa, y_inf (y linear in kappa, extrapolated to kappa = 0), the prediction c sqrt(kappa_z), and F'' against -c eta/sqrt(kappa_z)"""
    mpm = mp()
    x, f, g = res["end"]
    kap = f**2 - x**2 - 1
    h1, h2 = res["hist"][-2], res["hist"][-1]
    y2, y1 = h2[5], h1[5]
    k2, k1 = h2[4], h1[4]
    yinf = y2 - k2 * (y2 - y1) / (k2 - k1)
    eta_k = x + kap / x
    kz = res["kz"]
    sgn = 1 if f > 0 else -1
    out = {"eta": x, "eta_kappa": eta_k, "kappa_end": kap, "F": f, "g": g, "yinf": yinf, "y_end": y2, "kz": kz, "F2": res["F2"], "n": res["n"], "sgn": sgn}
    if kz is not None:
        cc = eta_k * mpm.sqrt(eta_k**2 + 2) / (2 * mpm.sqrt(2) * f**2)
        out["c"] = cc
        out["pred"] = cc * mpm.sqrt(kz)
        out["F2_lin"] = -sgn * cc * eta_k / mpm.sqrt(kz)
    return out


# ---------------------------------------------------------------------------------------------------------------
# the continuation below the crossing: F''' = x(eta, F, F') downward in eta, x the root of N nearest to the extrapolated F''
# ---------------------------------------------------------------------------------------------------------------
DP_C = ("0", "1/5", "3/10", "4/5", "8/9", "1", "1")
DP_A = (
    (),
    ("1/5",),
    ("3/40", "9/40"),
    ("44/45", "-56/15", "32/9"),
    ("19372/6561", "-25360/2187", "64448/6561", "-212/729"),
    ("9017/3168", "-355/33", "46732/5247", "49/176", "-5103/18656"),
    ("35/384", "0", "500/1113", "125/192", "-2187/6784", "11/84"),
)
DP_B5 = ("35/384", "0", "500/1113", "125/192", "-2187/6784", "11/84", "0")
DP_B4 = ("5179/57600", "0", "7571/16695", "393/640", "-92097/339200", "187/2100", "1/40")
G_TURN = 1e3
COMPLEX_TOL = 1e-3
COMPLEX_H = 1e-9
MUT_FLOW_STEPS = 8000
MUT_CONT_SECONDS = 120


FAR_RATIO = 100
GAP_BOUND = 10
START_FRAC = 0.1
BOUND_H_REL = 1e-9
GROW_MAX = 2
FOLLOWERS = ("rank", "rank-off", "bound-off")


class ComplexRoot(Exception):
    """the root of N nearest to the extrapolated F'' is not real at a stage point"""


class FarUndefined(Exception):
    """a step whose kappa changes sign has no far root at one of its ends"""


class Undetermined(Exception):
    """the followed root cannot be told from another one"""


def _frac(s, mpm):
    n, _, d = s.partition("/")
    return mpm.mpf(n) / mpm.mpf(d) if d else mpm.mpf(n)


def cubic_roots(a, xref, dps):
    """the three roots of a3 x^3 + a2 x^2 + a1 x + a0: Newton from xref, then the quadratic of the deflated cubic"""
    mpm = mp()
    a3, a2, a1, a0 = a
    xx = xref
    tol = mpm.mpf(10) ** (-(dps - 8))
    for _ in range(200):
        G = ((a3 * xx + a2) * xx + a1) * xx + a0
        dG = (3 * a3 * xx + 2 * a2) * xx + a1
        if dG == 0:
            return list(mpm.polyroots([a3, a2, a1, a0], maxsteps=500, extraprec=4 * dps))
        stp = G / dG
        xx -= stp
        if abs(stp) <= tol * abs(xx):
            break
    else:
        return list(mpm.polyroots([a3, a2, a1, a0], maxsteps=500, extraprec=4 * dps))
    b2 = a3
    b1 = a2 + a3 * xx
    b0 = a1 + b1 * xx
    sq = mpm.sqrt(b1 * b1 - 4 * b2 * b0)
    q = -(b1 + sq) / 2 if abs(b1 + sq) >= abs(b1 - sq) else -(b1 - sq) / 2
    if q == 0:
        return [xx, mpm.mpf(0), mpm.mpf(0)]
    return [xx, q / b2 if b2 != 0 else mpm.inf, b0 / q]


def nearest_root(co, eta, F, g, xref, dps, rule=None):
    """(x, roots): the root of N(eta, F, g, x) nearest to xref (rule 'largest': the largest real part).  A root with an imaginary part is a stage's view of a
    near-double root: its real part is used when |Im| <= COMPLEX_TOL |x - x3| (x3 the third root), otherwise ComplexRoot is raised"""
    mpm = mp()
    a = [cc(F, g, eta) for cc in co]
    rts = cubic_roots(a, xref, dps)
    if rule == "largest":
        x = max(rts, key=lambda r: mpm.re(r))
    else:
        x = min(rts, key=lambda r: abs(r - xref))
    return _real_part(x, rts, xref, dps), rts


def _real_part(x, rts, xref, dps):
    """the real part of the followed root x: ComplexRoot when its imaginary part exceeds COMPLEX_TOL of its distance to the farthest root"""
    mpm = mp()
    if abs(mpm.im(x)) > mpm.mpf(10) ** (-(dps - 12)) * (abs(x) + abs(xref)):
        far = max(rts, key=lambda r: abs(r - x))
        if abs(mpm.im(x)) > mpm.mpf(COMPLEX_TOL) * abs(far - x):
            raise ComplexRoot()
    return mpm.re(x)


def rhs_root(co, dps, rule):
    """the system (F, g)' = (g, x), x the root of N nearest to the extrapolated one"""
    def f(eta, Y, xr):
        x, rts = nearest_root(co, eta, Y[0], Y[1], xr, dps, rule)
        return [Y[1], x], x, rts
    return f


def kappa_of(eta, Y):
    return Y[0] * Y[0] - eta * eta - 1


def rank_order(rts, dps):
    """the indices of the roots by real part; a complex pair ties and is ordered by the sign of the imaginary part"""
    mpm = mp()
    cut = mpm.mpf(10) ** (-(dps - 12)) * max(abs(r) for r in rts)
    cx = [i for i, r in enumerate(rts) if abs(mpm.im(r)) > cut]
    mid = sum(mpm.re(rts[i]) for i in cx) / 2 if len(cx) == 2 else None
    key = [(mid, mpm.im(r)) if mid is not None and i in cx else (mpm.re(r), 0) for i, r in enumerate(rts)]
    return sorted(range(len(rts)), key=lambda i: key[i])


def far_side(rts):
    """(side, index) of the far root, whose modulus exceeds FAR_RATIO times the second largest: side 0 when it is negative, 2 when positive; (None, None) when no root is far"""
    mpm = mp()
    mods = sorted(((abs(r), i) for i, r in enumerate(rts)), reverse=True)
    if mods[0][0] > FAR_RATIO * mods[1][0]:
        return (0 if mpm.re(rts[mods[0][1]]) < 0 else 2), mods[0][1]
    return None, None


class RankFollow:
    """the follower of conical_offgrid.md 12.6: the root of rank r among the three roots of the cubic sorted by real part.  nearest=True takes the nearest root as 12.1
    (mutation rank-off), bound=False drops the gap bound and the resolution floor (mutation bound-off), far=False drops the far-root shift (planted cubics without a kappa-curve)"""

    def __init__(self, co, dps, nearest=False, bound=True, far=True):
        mpm = mp()
        self.co, self.dps, self.nearest, self.bound, self.far = co, dps, nearest, bound, far
        self.floor = mpm.mpf(10) ** (-(dps - 12) / mpm.mpf(2))
        self.r = self.side = self.pos = self.last = self.fin_rank = None
        self.start_ratio = self.start_ratio_x0 = None
        self.far_followed = False

    def roots(self, eta, Y, xref):
        a = [cc(Y[0], Y[1], eta) for cc in self.co]
        return cubic_roots(a, xref, self.dps)

    def begin(self, eta, Y, x0):
        """r is the rank of the root nearest to x0, which must be nearer than START_FRAC of its distance to the next root"""
        mpm = mp()
        x0 = mpm.mpf(x0)
        rts = self.roots(eta, Y, x0)
        n = min(range(3), key=lambda i: abs(rts[i] - x0))
        others = [j for j in range(3) if j != n]
        nxt = min(abs(rts[j] - rts[n]) for j in others)
        self.start_ratio = abs(rts[n] - x0) / nxt if nxt != 0 else mpm.inf
        self.start_ratio_x0 = abs(rts[n] - x0) / min(abs(rts[j] - x0) for j in others)
        if not self.nearest and not self.start_ratio < START_FRAC:
            raise Undetermined("start")
        self.commit(eta, Y, rts, n)

    def _pick(self, eta, Y, xref):
        rts = self.roots(eta, Y, xref)
        if self.nearest:
            return rts, min(range(3), key=lambda i: abs(rts[i] - xref))
        rank = self.r
        if self.far and not self.far_followed and (kappa_of(eta, Y) > 0) != self.pos:
            side, _ = far_side(rts)
            if side is None or self.side is None:
                raise FarUndefined()
            rank += (side == 0) - (self.side == 0)
        if not 0 <= rank <= 2:
            raise Undetermined("rank")
        return rts, rank_order(rts, self.dps)[rank]

    def root(self, eta, Y, xref):
        """(x, roots, index) of the followed root at a state.  The rank moves by the far root's change of side when kappa changes sign against the last accepted state"""
        rts, idx = self._pick(eta, Y, xref)
        self.last = idx
        return _real_part(rts[idx], rts, xref, self.dps), rts, idx

    def commit(self, eta, Y, rts, idx):
        self.pos = kappa_of(eta, Y) > 0
        self.r = rank_order(rts, self.dps).index(idx)
        side, fi = far_side(rts) if self.far else (None, None)
        self.side, self.far_followed = side, fi == idx
        self.fin_rank = None if side is None else self.r - (side == 0)

    def bound_error(self, eta, Ye, x5, rts, idx):
        """GAP_BOUND |x5 - x4| / g with x4 the followed root at the embedded state and g the distance from x5 to the nearest other root; inf when the embedded state has no
        real followed root.  The step is accepted when this is at most 1"""
        mpm = mp()
        g = min(abs(rts[j] - rts[idx]) for j in range(3) if j != idx)
        try:
            rts4, idx4 = self._pick(eta, Ye, x5)
            x4 = _real_part(rts4[idx4], rts4, x5, self.dps)
        except (ComplexRoot, FarUndefined, Undetermined):
            return mpm.inf
        return GAP_BOUND * abs(x5 - x4) / g if g != 0 else (mpm.inf if x5 != x4 else mpm.mpf(0))


def rhs_follow(fol):
    """the system (F, g)' = (g, x), x the root of rank r of the follower"""
    def f(eta, Y, xr):
        x, rts, _ = fol.root(eta, Y, xr)
        return [Y[1], x], x, rts
    return f


def continue_below(f, eta, Y, d0, eta_stop, dps=30, rtol="1e-12", atol="1e-30", cap=0.02, eta_cap=0.05, h_min_rel=None, max_steps=3000000,
                   stop=None, marks=(), observe=None, t_max=None, x0=None, follow=None):
    """Dormand-Prince 5(4) in eta downward from (eta, Y = (F, F', ...)) with the system f(eta, Y, xr) -> (dY, x, roots).
    x0 is the F'' to start from.  The step is at most cap * max(distance travelled, d0) and eta_cap * eta, and is rejected when the embedded error exceeds rtol or when a stage's root is complex;
    each eta in marks (descending) is landed on exactly.  stop(eta, Y, x, roots) returns a label or None after each accepted step.
    follow is a RankFollow whose root f takes: a step is also rejected when it fails the gap bound or when |F''| grows by more than GROW_MAX in a step that changes the sign of kappa,
    and the label is UNDETERMINED when the start, the rank, the far root or the gap cannot be resolved.
    Returns the label, the final state, counts, and the smallest relative distance of the followed root to another root."""
    mpm = mp()
    mpm.mp.dps = dps
    rtol, atol = mpm.mpf(rtol), mpm.mpf(atol)
    cf = [[_frac(s, mpm) for s in row] for row in DP_A]
    cc = [_frac(s, mpm) for s in DP_C]
    b5 = [_frac(s, mpm) for s in DP_B5]
    b4 = [_frac(s, mpm) for s in DP_B4]
    eta = mpm.mpf(eta)
    eta0 = eta
    Y = [mpm.mpf(v) for v in Y]
    n = len(Y)
    marks = [mpm.mpf(m) for m in marks]
    d0 = mpm.mpf(d0)
    hmin_rel = mpm.mpf(10) ** (-(dps - 10)) if h_min_rel is None else mpm.mpf(h_min_rel)
    h = -d0 * mpm.mpf("1e-3")
    x0 = mpm.mpf(x0) if x0 is not None else Y[2]
    label = reason = None
    rts = None
    if follow is not None:
        try:
            follow.begin(eta, Y, x0)
        except Undetermined:
            label, reason = "UNDETERMINED", "start: the flow's F'' is not within 0.1 of the gap to the next root"
    x = x0
    if label is None:
        _, x, rts0 = f(eta, Y, x0)
        if follow is not None:
            rts = rts0
            if observe is not None:
                observe("start", eta, Y, x, rts)
    xprev = eprev = None
    nacc = nrej = ncomplex = nbound = 0
    gap = (mpm.inf, None)
    t0 = time.time()
    k1 = None
    last_fail = None
    h_floor = lambda h, eta: abs(h) < BOUND_H_REL * max(eta0 - eta, d0)
    while label is None:
        if nacc >= max_steps or (t_max is not None and time.time() - t0 > t_max):
            label = "STEPLIMIT"
            break
        hcap = mpm.mpf(cap) * max(eta0 - eta, d0)
        if eta_cap is not None:
            hcap = min(hcap, mpm.mpf(eta_cap) * eta)
        if abs(h) > hcap:
            h = -hcap
        target = marks[0] if marks else eta_stop
        landing = eta + h <= target
        if landing:
            h = target - eta
        if abs(h) < hmin_rel * max(abs(eta), mpm.mpf("1e-3")):
            label = "COMPLEX" if last_fail == "complex" else "TINYSTEP"
            break
        slope = (x - xprev) / (eta - eprev) if xprev is not None else 0
        try:
            K = []
            for s in range(7):
                if s == 0 and k1 is not None:
                    K.append(k1)
                    continue
                es = eta + cc[s] * h
                Ys = [Y[i] + h * sum(cf[s][j] * K[j][i] for j in range(s)) for i in range(n)]
                K.append(f(es, Ys, x + slope * (es - eta))[0])
            Yn = [Y[i] + h * sum(b5[j] * K[j][i] for j in range(7)) for i in range(n)]
            Ye = [Y[i] + h * sum(b4[j] * K[j][i] for j in range(7)) for i in range(n)]
            err = max(abs(Yn[i] - Ye[i]) / (atol + rtol * abs(Yn[i])) for i in range(n))
        except ComplexRoot:
            ncomplex += 1
            last_fail = "complex"
            h = h / 4
            if abs(h) < COMPLEX_H * max(eta0 - eta, d0):
                label = "COMPLEX"
            continue
        except FarUndefined:
            last_fail = "far"
            h = h / 2
            if h_floor(h, eta):
                label, reason = "UNDETERMINED", "far root: not defined at a step that changes the sign of kappa"
            continue
        except Undetermined:
            label, reason = "UNDETERMINED", "rank: the followed rank leaves 0..2"
            continue
        if err > 1:
            nrej += 1
            last_fail = "error"
            h = h * max(mpm.mpf("0.2"), mpm.mpf("0.9") * err ** mpm.mpf("-0.2"))
            continue
        en = eta + h
        try:
            dYn, xn, rts_n = f(en, Yn, x + slope * h)
            if follow is not None:
                idx = follow.last
                errb = follow.bound_error(en, Ye, xn, rts_n, idx) if follow.bound else 0
        except ComplexRoot:
            ncomplex += 1
            last_fail = "complex"
            h = h / 4
            if abs(h) < COMPLEX_H * max(eta0 - eta, d0):
                label = "COMPLEX"
            continue
        except FarUndefined:
            last_fail = "far"
            h = h / 2
            if h_floor(h, eta):
                label, reason = "UNDETERMINED", "far root: not defined at a step that changes the sign of kappa"
            continue
        except Undetermined:
            label, reason = "UNDETERMINED", "rank: the followed rank leaves 0..2"
            continue
        if follow is not None:
            if errb > 1:
                nrej += 1
                nbound += 1
                last_fail = "bound"
                h = h * max(mpm.mpf("0.2"), mpm.mpf("0.9") * max(err, errb) ** mpm.mpf("-0.2"))
                if h_floor(h, eta):
                    label, reason = "UNDETERMINED", "near-double root: the step error moves the followed root by more than a tenth of its gap"
                continue
            if (kappa_of(en, Yn) > 0) != (kappa_of(eta, Y) > 0) and abs(xn) > GROW_MAX * abs(x):
                nrej += 1
                last_fail = "growth"
                h = h / 2
                continue
        eprev, xprev = eta, x
        eta, Y, x, rts = (target if landing else en), Yn, xn, rts_n
        k1 = dYn
        nacc += 1
        if follow is not None:
            follow.commit(eta, Y, rts, idx)
        if rts is not None:
            gp = sorted(abs(r - x) for r in rts)[1] / (abs(x) if x != 0 else max(abs(r) for r in rts))
            if gp < gap[0]:
                gap = (gp, eta)
            if follow is not None and follow.bound and gp < follow.floor:
                label, reason = "UNDETERMINED", "near-double root: the relative gap is below the resolution of the roots"
        fac = mpm.mpf(5) if err == 0 else min(mpm.mpf(5), max(mpm.mpf("0.2"), mpm.mpf("0.9") * err ** mpm.mpf("-0.2")))
        h = h * fac
        if landing and marks:
            marks.pop(0)
            if observe is not None:
                observe("mark", eta, Y, x, rts)
        elif observe is not None:
            observe("step", eta, Y, x, rts)
        if stop is not None and label is None:
            label = stop(eta, Y, x, rts)
        if label is None and eta <= eta_stop:
            label = "ETASTOP"
    return {"label": label, "reason": reason, "eta": eta, "Y": Y, "x": x, "roots": rts, "acc": nacc, "rej": nrej, "complex": ncomplex, "nbound": nbound, "gap": gap, "t": time.time() - t0}


# ---------------------------------------------------------------------------------------------------------------
# the end of a continuation
# ---------------------------------------------------------------------------------------------------------------
F_ZERO = 1e-6
KAPPA_E_FRAC = 0.1


def hermite_zero(e0, v0, d0, e1, v1, d1):
    """the zero in (e0, e1) of the cubic Hermite interpolant of v with slopes d0, d1 (200-step bisection); None when v does not change sign"""
    mpm = mp()
    if v0 * v1 > 0:
        return None
    h = e1 - e0

    def H(t):
        t2, t3 = t * t, t * t * t
        return (2 * t3 - 3 * t2 + 1) * v0 + (t3 - 2 * t2 + t) * h * d0 + (-2 * t3 + 3 * t2) * v1 + (t3 - t2) * h * d1
    lo, hi = mpm.mpf(0), mpm.mpf(1)
    for _ in range(200):
        mid = (lo + hi) / 2
        if H(mid) * v0 > 0:
            lo = mid
        else:
            hi = mid
    return e0 + h * (lo + hi) / 2


def hermite_value(e0, v0, d0, e1, v1, d1, e):
    h = e1 - e0
    t = (e - e0) / h
    t2, t3 = t * t, t * t * t
    return (2 * t3 - 3 * t2 + 1) * v0 + (t3 - 2 * t2 + t) * h * d0 + (-2 * t3 + 3 * t2) * v1 + (t3 - t2) * h * d1


def quad_roots(b2, b1, b0):
    """the real roots of b2 x^2 + b1 x + b0 ascending, None when complex"""
    mpm = mp()
    disc = b1 * b1 - 4 * b2 * b0
    if disc < 0:
        return None
    q = -(b1 + (mpm.sqrt(disc) if b1 >= 0 else -mpm.sqrt(disc))) / 2
    return sorted([q / b2, b0 / q]) if q != 0 else sorted([mpm.mpf(0), -b1 / b2])


def make_stop(regular=False, co=None, fol=None, eta_kappa=None):
    """the labels of the stops: a3->0 (kappa <= 0 after kappa > 0: a transversal contact), a turning point with F' -> infinity (labelled a3->0 when the fit kappa = kappa_e + c/F'
    has |kappa_e| <= KAPPA_E_FRAC kappa, else turn), F->0 (F reaches 1e-6 of its starting sign).
    regular=True (12.6) passes every change of the sign of kappa: stop.info["cross"] lists each one, read at the zero of the Hermite cubic of kappa between the last two accepted steps,
    with the secant zero beside it, F, F' there, F'' as the root of rank fol.fin_rank of the quadratic of the cubic at kappa = 0, and its distance below eta_kappa"""
    hist = []
    info = {}
    seen = []
    sign = []
    last = []
    prev = []
    info["cross"] = []

    def begin(eta, F, g, x):
        prev[:] = [(eta, F, g, x)]
        if F * F - eta * eta - 1 > 0:
            seen.append(1)

    def crossing(p, n):
        mpm = mp()
        (e0, F0, g0, x0), (e1, F1, g1, x1) = p, n
        k0, k1 = F0 * F0 - e0 * e0 - 1, F1 * F1 - e1 * e1 - 1
        ez = hermite_zero(e0, k0, 2 * (F0 * g0 - e0), e1, k1, 2 * (F1 * g1 - e1))
        Fz, gz = hermite_value(e0, F0, g0, e1, F1, g1, ez), hermite_value(e0, g0, x0, e1, g1, x1, ez)
        rec = {"up": k1 > 0, "eta": ez, "eta_secant": e0 - k0 * (e1 - e0) / (k1 - k0), "F": Fz, "g": gz, "eta_prev": e0, "eta_next": e1, "x_prev": x0, "x_next": x1}
        if eta_kappa is not None:
            rec["below"] = eta_kappa - ez
        if co is not None and fol is not None and fol.fin_rank is not None and 0 <= fol.fin_rank <= 1:
            r2 = quad_roots(*[cc(Fz, gz, ez) for cc in co][1:])
            if r2 is not None:
                rec["x"] = r2[fol.fin_rank]
        return rec

    def stop(eta, Y, x, rts):
        if regular and prev:
            F, g = Y[0], Y[1]
            if seen and (F * F - eta * eta - 1 > 0) != (prev[0][1] ** 2 - prev[0][0] ** 2 - 1 > 0):
                info["cross"].append(crossing(prev[0], (eta, F, g, x)))
            prev[:] = [(eta, F, g, x)]
        lab = _stop(eta, Y, x, rts)
        if lab == "F->0":
            info["prev"] = last[0] if last else None
        last[:] = [(eta, Y[0], Y[1])]
        return lab

    def _stop(eta, Y, x, rts):
        mpm = mp()
        F, g = Y[0], Y[1]
        if not sign:
            sign.append(1 if F > 0 else -1)
        kap = F * F - eta * eta - 1
        if abs(g) >= 10:
            hist.append((abs(g), kap, abs(x)))
        if kap > 0:
            seen.append(1)
        if kap <= 0 and seen and not regular:
            info.update(kappa=kap, g=g)
            return "a3->0"
        if sign[0] * F <= F_ZERO:
            return "F->0"
        if abs(g) >= G_TURN:
            g2, k2, x2 = hist[-1]
            g1, k1, x1 = ([h for h in hist if h[0] <= g2 / 2] or hist[:1])[-1]
            c = (k1 - k2) / (1 / g1 - 1 / g2)
            ke = k2 - c / g2
            info.update(kappa=kap, g=g, kappa_e=ke, kappa_fit_c=c, p=mpm.log(x2 / x1) / mpm.log(g2 / g1))
            return "a3->0" if abs(ke) <= KAPPA_E_FRAC * abs(k2) else "turn"
        return None
    stop.info = info
    stop.begin = begin
    return stop


def zero_F(p0, p1):
    """the zero of F between the last two accepted points (eta, F, F') by the cubic Hermite interpolant, or by the tangent line when F has not changed sign"""
    mpm = mp()
    e1, F1, g1 = p1
    if p0 is None or F1 * p0[1] > 0:
        return e1 - F1 / g1
    e0, F0, g0 = p0
    d = e1 - e0

    def H(t):
        t2, t3 = t * t, t * t * t
        return (2 * t3 - 3 * t2 + 1) * F0 + (t3 - 2 * t2 + t) * d * g0 + (-2 * t3 + 3 * t2) * F1 + (t3 - t2) * d * g1
    lo, hi = mpm.mpf(0), mpm.mpf(1)
    for _ in range(200):
        mid = (lo + hi) / 2
        if H(mid) * F0 > 0:
            lo = mid
        else:
            hi = mid
    return e0 + d * (lo + hi) / 2


def end_record(res, stop):
    """the fields of a continuation's end"""
    mpm = mp()
    eta, (F, g), x = res["eta"], res["Y"][:2], res["x"]
    out = {"label": res["label"], "eta_end": mpm.nstr(eta, 17), "F_end": mpm.nstr(F, 17), "g_end": mpm.nstr(g, 12), "x_end": mpm.nstr(x, 12), "kappa_end": mpm.nstr(F * F - eta * eta - 1, 8),
           "acc": res["acc"], "rej": res["rej"], "complex": res["complex"], "bound_rej": res.get("nbound", 0), "gap_rel": mpm.nstr(res["gap"][0], 6), "gap_eta": None if res["gap"][1] is None else mpm.nstr(res["gap"][1], 17),
           "t": round(res["t"], 1)}
    if res.get("reason"):
        out["reason"] = res["reason"]
    if stop.info.get("cross"):
        out["cross"] = [{k: (v if isinstance(v, bool) else mpm.nstr(v, 17)) for k, v in c.items()} for c in stop.info["cross"]]
    if res["label"] == "F->0":
        out["eta_zero"] = mpm.nstr(zero_F(stop.info.get("prev"), (eta, F, g)), 12)
    if res["label"] == "COMPLEX" and res["roots"] is not None:
        out["roots_rel"] = [mpm.nstr(abs(r - x) / abs(x), 4) for r in res["roots"]]
    if res["label"] in ("a3->0", "turn"):
        info = stop.info
        out["kappa_e"] = mpm.nstr(info["kappa_e"], 6) if "kappa_e" in info else None
        out["sub"] = "vertical" if "kappa_e" in info else "transversal"
        if abs(g) >= G_TURN:
            u = abs(g) / (2 * abs(x))
            out["eta_e"] = mpm.nstr(eta - u, 17)
            out["F_e"] = mpm.nstr(F - g * abs(g) / abs(x), 17)
            out["x_over_g3"] = mpm.nstr(x / g**3, 8)
            out["p"] = mpm.nstr(info["p"], 6)
    return out


def classify_floor(p):
    """p = {1e-2: eta F', 1e-4: ..., 1e-6: ...}: 'log' when p(1e-6)/p(1e-4) is within 10% of 1, 'regular' when it is at most 0.05, else 'other'"""
    p4, p6 = p.get(1e-4), p.get(1e-6)
    if p4 is None or p6 is None or p4 == 0:
        return None, None
    r = p6 / p4
    return ("log" if abs(r - 1) <= 0.1 else "regular" if abs(r) <= 0.05 else "other"), r


def cont_dps(eta, d0):
    """digits for the continuation: eta - eta_kappa must be resolved to 14 digits at the scale d0 of the tangency"""
    mpm = mp()
    return max(DPS_CONT, int(mpm.ceil(mpm.log10(abs(eta) / d0))) + 16)


def run_continuation(co, state, x0, d0, rule=None, rtol="1e-12", dps=None, t_max=None, eta_stop="1e-6", marks=("1e-2", "1e-4", "1e-6"), eta_cap="0.05", curve=True,
                     p_of=None, capture=(), follower=None, eta_kappa=None, far=True, cap=0.02, observer=None, stop_cross=False):
    """continue_below from state = (eta, F, F') with F'' = x0; curve=False drops the kappa-curve and F stops (planted equations).
    follower 'rank', 'rank-off' or 'bound-off' (12.6) follows the rank of the root and passes the crossings of kappa = 0, which are read below eta_kappa (default: the start);
    far=False takes the planted cubic to have no far root; stop_cross=True stops at the first crossing of kappa = 0 (label CROSSED)"""
    mpm = mp()
    if dps is None:
        dps = cont_dps(state[0], d0)
    mpm.mp.dps = dps
    eta, F, g = [mpm.mpf(v) for v in state]
    fol = None
    if follower:
        fol = RankFollow(co, dps, nearest=follower == "rank-off", bound=follower != "bound-off", far=far)
        f = rhs_follow(fol)
        stop = make_stop(True, co, fol, eta if eta_kappa is None else mpm.mpf(eta_kappa)) if curve else (lambda *a: None)
    else:
        f = rhs_root(co, dps, rule)
        stop = make_stop() if curve else (lambda *a: None)
    if stop_cross:
        inner = stop

        def stop(eta, Y, x, rts):
            lab = inner(eta, Y, x, rts)
            return "CROSSED" if lab is None and inner.info["cross"] else lab
        stop.begin, stop.info = inner.begin, inner.info
    marks_p = {}
    caps = {}
    p_of = p_of or (lambda e, gg: e * gg)

    def observe(kind, e, Y, x, rts):
        if kind == "start":
            if hasattr(stop, "begin"):
                stop.begin(e, Y[0], Y[1], x)
            return
        if kind == "mark":
            marks_p[float(e)] = p_of(e, Y[1])
        for m in capture:
            if m not in caps and eta - e >= m * d0:
                caps[m] = (e, Y[0], Y[1], x)
        if observer is not None:
            observer(kind, e, Y, x, rts)
    res = continue_below(f, eta, [F, g], d0, mpm.mpf(eta_stop), dps=dps, rtol=rtol, stop=stop, marks=marks, observe=observe, x0=x0, t_max=t_max,
                         eta_cap=None if eta_cap is None else mpm.mpf(eta_cap), cap=cap, follow=fol)
    out = end_record(res, stop if curve else make_stop())
    out["dps"] = dps
    out["rtol"] = rtol
    if follower:
        out["follower"] = follower
        out["start_ratio"] = None if fol.start_ratio is None else mpm.nstr(fol.start_ratio, 6)
    if res["label"] == "ETASTOP":
        kind, r = classify_floor(marks_p)
        out["floor"] = kind
        out["p"] = {k: mpm.nstr(v, 8) for k, v in marks_p.items()}
        out["p_ratio"] = None if r is None else mpm.nstr(r, 6)
    out["end_label"] = end_label(out)
    res["caps"] = caps
    return out, res


def end_label(o):
    """the label of the task: F->0, F->inf, fold, a3->0, floor (a log end at eta = 0), regular (a regular crossing of eta = 0), else other:<stop>"""
    lab = o["label"]
    if lab == "UNDETERMINED":
        return "undetermined"
    if lab == "CROSSED":
        return "crossed"
    if lab == "COMPLEX":
        return "fold"
    if lab == "ETASTOP":
        return {"regular": "regular", "log": "floor", "other": "floor?"}.get(o.get("floor"), "other:ETASTOP")
    if lab in ("a3->0", "F->0", "turn"):
        return lab
    return "other:" + lab


# ---------------------------------------------------------------------------------------------------------------
# the records
# ---------------------------------------------------------------------------------------------------------------
GATE = 1e-8
RATIO_TOL = 2e-3
F2_TOL = 1e-3
STEP_TOL = 1e-6
N_TOL = 1e-30
Y_ZERO_FRAC = 1e-2
DELTA = 1e-4
COMPLEX_207 = {(2.0, 1e4): "TINYSTEP", (-2.0, -1e4): "TINYSTEP", (4.0, 3e4): "TINYSTEP", (8.0, 1e5): "TINYSTEP", (128.0, -1e6): "TINYSTEP",
               (5.0, 3e4): "F->0", (12.0, 1e5): "F->0", (24.0, 3e5): "F->0", (64.0, 1e6): "F->0", (128.0, -3e6): "F->0"}


def approach(fi, c, xs, dps=DPS):
    """the state of the walker (double-double) at eta* + DELTA max(1, eta*), as mpf"""
    mpm = mp()
    mpm.mp.dps = dps
    x0 = float(mpm.mpf(xs) + mpm.mpf(DELTA) * max(1, mpm.mpf(xs)))
    j = run_offgrid(["walk", "--prec", "dd", "--fi", repr(float(fi)), "--c", repr(float(c)), "--to", repr(x0)])
    state = [sum(mpm.mpf(v) for v in j[k]) for k in ("F", "F1", "F2")]
    return j, mpm.mpf(j["x"]), state


def approach185(fi, c, xs, dps=DPS):
    """#185's approach: conical_global walk (order 30, tolerance 1e-32) to eta* + 1e-4, as conical_eta0.kappa_cross"""
    ce = eta0()
    mpm = ce.mp
    mpm.mp.dps = dps
    jj = ce.crate_json(["walk", fi, c, repr(float(mpm.mpf(xs) + mpm.mpf("1e-4"))), 30, "1e-32", 0.5])
    return jj, mpm.mpf(jj["x"]), [mpm.mpf(v[0]) + mpm.mpf(v[1]) for v in jj["state"]]


def classify_flow(co, xs, x, state, mut=None, dps=DPS):
    """the flow at the two step sizes and the numbers the classification rule uses"""
    mpm = mp()
    r1 = flow_to_kappa(co, state, x, xs, H_FLOW[0], dps, mut)
    r2 = flow_to_kappa(co, state, x, xs, H_FLOW[1], dps, mut)
    s1, s2 = summarize_flow(r1, dps), summarize_flow(r2, dps)
    return r1, r2, s1, s2


def judge(co, rec_xs, s1, s2, mut=None):
    """the rule: class 'crossing' when every criterion holds, else 'other' with the failed criteria.  'y0' (y_inf = 0, so the C1 rule applies): y does not change sign and
    |y| <= Y_ZERO_FRAC c sqrt|kappa| down to the floor, or |y_inf| <= Y_ZERO_FRAC c sqrt(kappa_z)"""
    mpm = mp()
    sgn = s2["sgn"]
    out = {"eta_kappa": s2["eta_kappa"], "kappa_end": s2["kappa_end"], "yinf": s2["yinf"], "kz": s2["kz"], "F2": s2["F2"], "n": s2["n"]}
    fail = []
    x, f = s2["eta_kappa"], s2["F"]
    if mut == "gate-shift":
        rec_xs = mpm.mpf(rec_xs) + mpm.mpf("1e-6")
    gate = abs(x - mpm.mpf(rec_xs)) / max(1, abs(mpm.mpf(rec_xs)))
    out["gate"] = gate
    if gate >= GATE:
        fail.append("gate")
    if s2["kz"] is None:
        cc = x * mpm.sqrt(x**2 + 2) / (2 * mpm.sqrt(2) * f**2)
        out["c"] = cc
        out["ratio_logend"] = abs(s2["y_end"]) / (cc * mpm.sqrt(abs(s2["kappa_end"])))
        fail.append("y0" if out["ratio_logend"] <= Y_ZERO_FRAC else "no_sign_change")
        return "other", out, fail
    pred = s2["pred"] * (mpm.mpf("1.003") if mut == "pred-scale" else 1)
    ratio = sgn * s2["yinf"] / pred
    out["pred"], out["ratio"] = pred, ratio
    out["F2_lin"] = s2["F2_lin"]
    out["F2_ratio"] = s2["F2"] / s2["F2_lin"]
    if abs(ratio) <= Y_ZERO_FRAC:
        fail.append("y0")
        return "other", out, fail
    out["d_h"] = max(abs(s1["eta_kappa"] - s2["eta_kappa"]) / s2["eta_kappa"], abs(s1["yinf"] - s2["yinf"]) / abs(s2["yinf"]), abs(s1["F2"] - s2["F2"]) / abs(s2["F2"]))
    a = [cc(f, s2["g"], s2["eta"]) for cc in co]
    F2 = s2["F2"]
    terms = [abs(a[0] * F2**3), abs(a[1] * F2**2), abs(a[2] * F2), abs(a[3])]
    out["nres"] = abs(((a[0] * F2 + a[1]) * F2 + a[2]) * F2 + a[3]) / sum(terms)
    if not sgn * s2["yinf"] > 0:
        fail.append("sign")
    if abs(ratio - 1) >= RATIO_TOL:
        fail.append("ratio")
    if abs(out["F2_ratio"] - 1) >= F2_TOL:
        fail.append("F2")
    if out["d_h"] >= STEP_TOL:
        fail.append("step")
    if out["nres"] >= N_TOL:
        fail.append("N")
    return ("crossing" if not fail else "other"), out, fail


# ---------------------------------------------------------------------------------------------------------------
# planted equations
# ---------------------------------------------------------------------------------------------------------------
PLANT_A = "1e-6"
PLANT_B0 = "1e3"
PLANT_ETA = "1.5"
PLANT_K0 = 1000
PLANT_KLOG = "1e-12"


def planted_flow_system(co, A=None, B0=None, D=None):
    """N_p = N - R with R(eta, F) = N(eta, F, G, X) so that every solution of F' = G(eta, F) solves N_p = 0: G = eta/(2F) + A + B(eta) kappa with A B = c^2 (a crossing with
    y_inf = A at kappa_z = A/B), or G = eta/(2F) + B0 kappa (y = B0 kappa -> 0: a log end), or with D, G = eta/(2F) + D + B0 kappa (kappa crosses 0 downward at finite F'').
    Returns the coefficient list of N_p and (G, X = G_eta + G_F G)"""
    ce = eta0()
    sp = ce.sp
    e, F = ce.ETA, ce.F0
    kap = F**2 - e**2 - 1
    if A is not None:
        Ar = sp.Rational(A)
        B = e**2 * (e**2 + 2) / (8 * (e**2 + 1) ** 2 * Ar)
        Gx = e / (2 * F) + Ar + B * kap
    elif D is not None:
        Gx = e / (2 * F) + sp.Rational(D) + sp.Rational(B0) * kap
    else:
        Gx = e / (2 * F) + sp.Rational(B0) * kap
    Xx = sp.diff(Gx, e) + sp.diff(Gx, F) * Gx
    G, X = [sp.lambdify((e, F), ex, "mpmath") for ex in (Gx, Xx)]

    def a0p(Fv, g, eta):
        gg, xx = G(eta, Fv), X(eta, Fv)
        a = [cc(Fv, gg, eta) for cc in co]
        return co[3](Fv, g, eta) - (((a[0] * xx + a[1]) * xx + a[2]) * xx + a[3])
    return list(co[:3]) + [a0p], (G, X)


def planted_start(GX, eta_c, kz, K0=PLANT_K0, n=64, dps=DPS):
    """(eta, F, F', F'') on the planted solution through (eta_c, sqrt(eta_c^2 + 1)), integrated upward by RK4 to kappa ~ -K0 kappa_z"""
    mpm = mp()
    mpm.mp.dps = dps
    G, X = GX
    eta = mpm.mpf(eta_c)
    F = mpm.sqrt(eta**2 + 1)
    h = K0 * kz / eta / n
    for _ in range(n):
        k1 = G(eta, F)
        k2 = G(eta + h / 2, F + h / 2 * k1)
        k3 = G(eta + h / 2, F + h / 2 * k2)
        k4 = G(eta + h, F + h * k3)
        F += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        eta += h
    return eta, F, G(eta, F), X(eta, F)


def planted_classify(kind, mut=None):
    """kind 'cross' or 'log': the planted equation through the same approach-free path (flow, summary, judge); returns (class, out, fail, truth)"""
    mpm = mp()
    mpm.mp.dps = DPS
    co = coef_fns()
    if kind == "cross":
        cop, GX = planted_flow_system(co, A=PLANT_A)
        Ar = mpm.mpf(PLANT_A)
        eta_c = mpm.mpf(PLANT_ETA)
        c = eta_c * mpm.sqrt(eta_c**2 + 2) / (2 * mpm.sqrt(2) * (eta_c**2 + 1))
        kz = Ar * Ar / c**2
        eta, F, g, x = planted_start(GX, eta_c, kz)
        truth = {"yinf": Ar, "eta_c": eta_c, "F2": GX[1](eta_c, mpm.sqrt(eta_c**2 + 1)), "kz": kz}
    else:
        cop, GX = planted_flow_system(co, B0=PLANT_B0)
        eta = mpm.mpf(PLANT_ETA)
        F = mpm.sqrt(eta**2 + 1 - mpm.mpf(PLANT_KLOG))
        g, x = GX[0](eta, F), GX[1](eta, F)
        truth = {"yinf": mpm.mpf(0)}
    r1 = flow_to_kappa(cop, [F, g, x], eta, mpm.mpf(PLANT_ETA), H_FLOW[0], DPS, mut)
    r2 = flow_to_kappa(cop, [F, g, x], eta, mpm.mpf(PLANT_ETA), H_FLOW[1], DPS, mut)
    s1, s2 = summarize_flow(r1), summarize_flow(r2)
    cls, out, fail = judge(cop, truth.get("eta_c", s2["eta_kappa"]), s1, s2, mut)
    out["F2_plant"] = GX[1](s2["eta"], s2["F"])
    return cls, out, fail, truth, cop, r2, s2


# ---------------------------------------------------------------------------------------------------------------
# the crate's Taylor walker as an independent check of the end, started past the tangency
# ---------------------------------------------------------------------------------------------------------------
CRATE_GLOBAL = os.path.join(CRATE, "target", "release", "conical_global")
CRATE_DZ = 100
CRATE_DMIN = 1e-9
CRATE_ROOM = 3
END_TOL = 1e-9


def crate_dz(d0):
    """the start of the crate check in units of d0: 100 d0, and not closer than CRATE_DMIN to the crossing (the crate's order-30
    series leaves double range for starts between 9e-11 and 3e-10 below it, see conical_kappa_ends_range.py)"""
    return max(CRATE_DZ, int(mp().ceil(mp().mpf(CRATE_DMIN) / d0)))


def _hl(v):
    mpm = mp()
    v = mpm.mpf(v)
    hi = float(v)
    return f"{hi!r}:{float(v - hi)!r}"


def crate_args(cap):
    """the state cap = (eta, F, F', F'') as the crate's walkstate takes it"""
    eta, F, g, x = cap
    return [repr(float(eta)), _hl(F), _hl(g), _hl(x)]


def crate_end(cap, eta_target, order=None, mutate=None):
    """(label, kind, xstar) of conical_global walkstate from the state cap = (eta, F, F', F'') toward eta_target (below the end); cap may be
    the four strings of crate_args; order is the crate's --order (its default 30 when None), mutate one of its own --mutate= names"""
    args = list(cap) if isinstance(cap[0], str) else crate_args(cap)
    extra = ([f"--order={order}"] if order else []) + ([f"--mutate={mutate}"] if mutate else [])
    p = subprocess.run([CRATE_GLOBAL, "walkstate"] + args + [repr(float(eta_target))] + extra, capture_output=True, text=True,
                       env=dict(os.environ, RAYON_NUM_THREADS="1"))
    if not p.stdout.strip():
        return f"crash exit {p.returncode}: {p.stderr.strip()[-120:]}", None, None
    j = json.loads(p.stdout.strip().splitlines()[-1])
    sing = j.get("sing") or {}
    return j["outcome"], sing.get("kind"), sing.get("xstar")


def crate_agrees(res, eta_e):
    """the crate's result agrees with the continuation's end eta_e: an a3->0 singularity within END_TOL (relative)"""
    mpm = mp()
    return bool(res[1] == "a3->0" and res[2] is not None and abs(mpm.mpf(res[2]) - eta_e) / max(1, eta_e) <= END_TOL)


def end_eta(o):
    mpm = mp()
    return mpm.mpf(o.get("eta_e") or o["eta_end"])


def end_agree(o1, o2):
    """labels equal and the end (eta_e, F_e) equal to END_TOL relative"""
    mpm = mp()
    if o1["end_label"] != o2["end_label"]:
        return False, "label"
    if o1["end_label"] not in ("a3->0", "turn"):
        return True, None
    d = abs(end_eta(o1) - end_eta(o2)) / max(1, abs(end_eta(o1)))
    k = "F_e" if "F_e" in o1 and "F_e" in o2 else "F_end"
    dF = abs(mpm.mpf(o1[k]) - mpm.mpf(o2[k])) / abs(mpm.mpf(o1[k]))
    return (d <= END_TOL and dF <= END_TOL), f"{float(d):.1e},{float(dF):.1e}"


# ---------------------------------------------------------------------------------------------------------------
# one record
# ---------------------------------------------------------------------------------------------------------------
def classify_row(rec, mut=None):
    """the row of the classification of one record, with the flow's end r2 and state s2 that the continuation starts from"""
    mpm = mp()
    fi, c, xs = rec["fi"], rec["c"], rec["xstar"]
    c = c[0] if isinstance(c, list) else c
    co = coef_fns()
    t0 = time.time()
    j, x, st = approach(fi, c, xs)
    r1, r2, s1, s2 = classify_flow(co, mpm.mpf(xs), x, st, mut)
    cls, o, fail = judge(co, xs, s1, s2, mut)
    row = {"fi": fi, "c": c, "xstar": xs, "class": cls, "fail": fail, "t_class": round(time.time() - t0, 1), "approach_steps": j["steps"]}
    for k in ("eta_kappa", "yinf", "kz", "F2", "pred", "ratio", "F2_lin", "F2_ratio", "d_h", "nres", "gate", "c", "ratio_logend"):
        if k in o and o[k] is not None:
            row[k] = mpm.nstr(o[k], 12)
    row["eta_minus_xstar"] = mpm.nstr(o["eta_kappa"] - mpm.mpf(xs), 6)
    row["n_flow"] = s2["n"]
    row["label_207"] = COMPLEX_207.get((float(fi), float(c)))
    return row, co, r2, s2


def process_record(rec, mut=None, do_continue=True, t_max=None):
    """class, y_inf, the numbers of the rule, and for a crossing its continuation (two tolerances, the crate)"""
    mpm = mp()
    row, co, r2, s2 = classify_row(rec, mut)
    cls = row["class"]
    if cls != "crossing" or not do_continue:
        return row
    end = r2["end"]
    d0 = s2["kz"] / s2["eta_kappa"]
    t1 = time.time()
    cont = {}
    dz = crate_dz(d0)
    zs = tuple(sorted({CRATE_DZ, dz}))
    o1, res1 = run_continuation(co, end, s2["F2"], d0, rtol="1e-12", t_max=t_max, capture=zs)
    o2, _ = run_continuation(co, end, s2["F2"], d0, rtol="1e-14", t_max=t_max)
    row["cont"] = o1
    row["cont_rtol14"] = {k: o2[k] for k in o2 if k in ("end_label", "eta_end", "eta_e", "F_e", "F_end", "acc", "rej", "t")}
    ok2, d2 = end_agree(o1, o2)
    row["agree_rtol"], row["agree_rtol_d"] = ok2, d2
    cap = res1["caps"].get(dz)
    if "eta_e" in o1:
        row["crate_in"] = {"target": repr(float(end_eta(o1)) * (1 - 1e-6)), "end_dist": mpm.nstr(mpm.mpf(end[0]) - end_eta(o1), 6),
                           "starts": {str(z): {"args": crate_args(c), "below": mpm.nstr(s2["eta_kappa"] - c[0], 6)} for z, c in sorted(res1["caps"].items())}}
    if o1["end_label"] != "a3->0" or "eta_e" not in o1:
        row["agree_crate"] = None
    elif cap is None or cap[0] - end_eta(o1) < CRATE_ROOM * CRATE_DMIN:
        row["crate"] = {"outcome": "not applicable", "kind": None, "xstar": None, "end_dist": mpm.nstr(mpm.mpf(end[0]) - end_eta(o1), 6)}
        row["agree_crate"] = None
    else:
        res = crate_end(cap, float(end_eta(o1)) * (1 - 1e-6))
        row["crate"] = {"outcome": res[0], "kind": res[1], "xstar": res[2]}
        row["agree_crate"] = crate_agrees(res, end_eta(o1))
    row["t_cont"] = round(time.time() - t1, 1)
    return row


AMEND_RTOLS = ("1e-12", "1e-14")
AMEND_REL = 1e-6


def amended_events(o, eta_kappa):
    """the events of an amended continuation: each crossing of kappa = 0 with its distance below eta_kappa, then the end (its label and its distance below eta_kappa)"""
    mpm = mp()
    ev = [("cross", mpm.mpf(c["below"])) for c in o.get("cross", [])]
    return ev + [(o["end_label"], eta_kappa - end_eta(o))]


FIRST_CROSS_TOL = 1e-9


def first_cross_agree(o1, o2):
    """(ok, detail) for 12.8: both runs found a first crossing of kappa = 0 and the two distances below eta_kappa differ by at most FIRST_CROSS_TOL of the first"""
    mpm = mp()
    c1, c2 = ((o.get("cross") or [None])[0] for o in (o1, o2))
    if c1 is None or c2 is None:
        return False, "no first crossing at " + " and ".join(f"rtol {o['rtol']}" for o, c in ((o1, c1), (o2, c2)) if c is None)
    d1, d2 = mpm.mpf(c1["below"]), mpm.mpf(c2["below"])
    rel = abs(d1 - d2) / abs(d1)
    return rel <= FIRST_CROSS_TOL, f"{float(rel):.1e}"


def amended_agree(o1, o2, eta_kappa):
    """(ok, detail): the two tolerances of 12.6 give the same events, each within AMEND_REL of its distance below eta_kappa, a vertical end within END_TOL of 12.3"""
    e1, e2 = amended_events(o1, eta_kappa), amended_events(o2, eta_kappa)
    if [k for k, _ in e1] != [k for k, _ in e2]:
        return False, "events " + ",".join(k for k, _ in e1) + " against " + ",".join(k for k, _ in e2)
    diffs = [abs(d1 - d2) / abs(d1) for (_, d1), (_, d2) in zip(e1, e2)]
    ok = all(d <= AMEND_REL for d in diffs[:-1])
    if o1["end_label"] in ("a3->0", "turn") and "eta_e" in o1 and "eta_e" in o2:
        ok_end, d_end = end_agree(o1, o2)
        return ok and ok_end, " ".join(f"{float(d):.1e}" for d in diffs[:-1]) + f" end {d_end}"
    return ok and diffs[-1] <= AMEND_REL, " ".join(f"{float(d):.1e}" for d in diffs)


def process_record_amended(rec, t_max=None, cap=0.02, rtols=AMEND_RTOLS, stop_cross=False):
    """12.6: the rank-continuity follower and the stop rule that passes the crossings of kappa = 0, at the tolerances rtols (default the two of AMEND_RTOLS), from the flow's end of the run of record;
    stop_cross stops each continuation at its first crossing (12.8)"""
    mpm = mp()
    row, co, r2, s2 = classify_row(rec)
    if row["class"] != "crossing":
        return row
    end, ek = r2["end"], s2["eta_kappa"]
    d0 = s2["kz"] / ek
    runs = {}
    for rtol in rtols:
        o, _ = run_continuation(co, end, s2["F2"], d0, rtol=rtol, t_max=t_max, follower="rank", eta_kappa=ek, cap=cap, stop_cross=stop_cross)
        runs[rtol] = o
    ok = detail = None
    if len(rtols) == 2 and not stop_cross:
        o1, o2 = (runs[r] for r in rtols)
        ok, detail = amended_agree(o1, o2, ek) if all(o["end_label"] != "undetermined" for o in (o1, o2)) else (False, "undetermined")
    row["amended"] = {"cap": cap, "rtols": list(rtols), "stop_cross": stop_cross, "runs": runs, "agree": ok, "agree_d": detail,
                      "t": round(sum(o["t"] for o in runs.values()), 1), "events": {r: [(k, mpm.nstr(d, 10)) for k, d in amended_events(o, ek)] for r, o in runs.items()}}
    return row


def crate_pass(paths, order, start="dz", mutate=None, out=print, sink=None):
    """the crate check again from the starts stored in the rows, at the crate's --order (and with one of its own mutations): `start` dz is the
    start the run used (the one order 30 was given), 100 is 100 d0.  Returns the result lines"""
    mpm = mp()
    mpm.mp.dps = 40
    rows = read_rows(paths)
    lines = []
    for key in sorted(rows):
        r = rows[key]
        ci = r.get("crate_in")
        if not ci or (r.get("cont") or {}).get("end_label") != "a3->0":
            continue
        z = max(ci["starts"], key=int) if start == "dz" else start
        st = ci["starts"].get(z)
        eta_e = mpm.mpf(r["cont"]["eta_e"])
        line = {"fi": key[0], "c": key[1], "order": order, "start": z, "mutate": mutate, "below": st["below"] if st else None, "end_dist": ci["end_dist"],
                "order30": (r.get("crate") or {}).get("outcome"), "xstar30": (r.get("crate") or {}).get("xstar")}
        if st is None:
            line.update(outcome="no start", kind=None, xstar=None, agree=None)
        else:
            res = crate_end(st["args"], float(ci["target"]), order=order, mutate=mutate)
            line.update(outcome=res[0], kind=res[1], xstar=res[2], agree=crate_agrees(res, eta_e),
                        vacuous=bool(mpm.mpf(ci["end_dist"]) < END_TOL * max(1, eta_e)))
            if res[2] is not None and line["xstar30"] is not None:
                line["d30"] = float(abs(mpm.mpf(res[2]) - mpm.mpf(line["xstar30"])) / max(1, eta_e))
        lines.append(line)
        if sink:
            sink.write(json.dumps(line) + "\n")
            sink.flush()
        out(f"{key} order {order} start {z}: {line['outcome']} {line['kind']} agree {line['agree']}" + (f" d30 {line['d30']:.1e}" if "d30" in line else ""))
    return lines


# ---------------------------------------------------------------------------------------------------------------
# controls
# ---------------------------------------------------------------------------------------------------------------
FOLLOWER_MUTATIONS = ("rank-off", "bound-off", "far-off")
MUTATIONS = ("cross-root", "old-root", "pred-scale", "gate-shift", "floor-p", "fold-blind") + FOLLOWER_MUTATIONS
MUTATION_TARGETS = {"cross-root": ("b",), "pred-scale": ("a", "b"), "gate-shift": ("a", "b"), "old-root": ("c",), "floor-p": ("d",), "fold-blind": ("d",),
                    "rank-off": ("e",), "bound-off": ("e",), "far-off": ("e",)}
CTRL_185 = (
    (1.5, 3000.0, 3.62378e-9, 1.95064e-5, 1.00017, -5607.753422),
    (2.0, 3000.0, 9.76452e-9, 4.39187e-5, 1.00022, -4547.849256),
    (-2.0, -3000.0, 9.76452e-9, -4.39187e-5, 1.00022, 4547.849256),
)
TOL_185 = {"d_eta": 1e-4, "yinf": 1e-5, "ratio": 2e-5, "F2": 1e-6}
TOL_PLANT = 1e-5
TOL_TANGENT = 1e-9
P_TOL = 0.01
FOLD_TOL = 2e-4


def crate_xstar(fi, c):
    p = subprocess.run([CRATE_GLOBAL, "walk", repr(float(fi)), repr(float(c))], capture_output=True, text=True, env=dict(os.environ, RAYON_NUM_THREADS="1"))
    return json.loads(p.stdout.strip().splitlines()[-1])["xstar"]


class Ctl:
    def __init__(self, out):
        self.out, self.rows = out, []

    def add(self, name, ok, detail):
        self.rows.append((name, bool(ok)))
        self.out(f"control {name}: {'ok' if ok else 'FAIL'}  {detail}")


def rel(a, b):
    mpm = mp()
    return abs(mpm.mpf(a) - mpm.mpf(b)) / abs(mpm.mpf(b))


def planted_poly(kind):
    """coefficient lambdas (args F, g, eta) of the planted ends: tangency 'clairaut' x^3/3 + eta x - g (F = C eta^2/2 + C^3 eta/3 + F0, F'' = C), 'floor' (x + g/eta)(x^2 + 1) (F = K ln eta),
    'turn' (x + 2 g^3)(x^2 + 1) (F = F1 + sqrt(eta - eta0)), 'fold' ((x - 2)^2 - (eta - 1))(x + 10) (F'' = 2 + sqrt(eta - 1))"""
    mpm = mp()
    one = lambda F, g, e: mpm.mpf(1)
    if kind == "clairaut":
        return [lambda F, g, e: mpm.mpf(1) / 3, lambda F, g, e: mpm.mpf(0), lambda F, g, e: e, lambda F, g, e: -g]
    if kind == "floor":
        return [one, lambda F, g, e: g / e, one, lambda F, g, e: g / e]
    if kind == "turn":
        return [one, lambda F, g, e: 2 * g**3, one, lambda F, g, e: 2 * g**3]
    if kind == "fold":
        return [one, lambda F, g, e: mpm.mpf(6), lambda F, g, e: -35 - e, lambda F, g, e: 50 - 10 * e]
    raise ValueError(kind)


E_ETA0 = 3
E_EPS = "1e-6"
E_DIV = 6
E_NEAREST = 1e-3
E_TOL = 1e-9
E3_TOL = 1e-9


def pair_poly(eps, eta0=E_ETA0):
    """e1/e2 (12.6): the cubic ((x - P)(x - Q) - eps^2)(x - S) with P = -1, Q = -(2 - t), S = 1, t = eta0 - eta, as coefficient lambdas of (F, g, eta)"""
    mpm = mp()
    eps, eta0 = mpm.mpf(eps), mpm.mpf(eta0)

    def PQ(e):
        t = eta0 - e
        return mpm.mpf(-1), t - 2
    return [lambda F, g, e: mpm.mpf(1), lambda F, g, e: -(sum(PQ(e)) + 1), lambda F, g, e: PQ(e)[0] * PQ(e)[1] - eps**2 + sum(PQ(e)),
            lambda F, g, e: -(PQ(e)[0] * PQ(e)[1] - eps**2)]


def pair_exact(eps, t, F0, g0):
    """(F, F', F'') of e1 at t = eta0 - eta: F'' = (P + Q)/2 + sqrt((P - Q)^2/4 + eps^2), the followed middle root, and its two integrals in eta (L = 1)"""
    mpm = mp()
    eps, t = mpm.mpf(eps), mpm.mpf(t)
    e = 2 * eps

    def S1(u):
        u = mpm.mpf(u)
        return (u * mpm.sqrt(u * u + e * e) + e * e * mpm.asinh(u / e)) / 2 if e != 0 else u * abs(u) / 2

    def S2(u):
        u = mpm.mpf(u)
        return (mpm.sqrt(u * u + e * e) ** 3 / 3 + e * e * (u * mpm.asinh(u / e) - mpm.sqrt(u * u + e * e))) / 2 if e != 0 else abs(u) ** 3 / 6
    X1 = -(3 * t - t * t / 2) / 2 + (S1(t - 1) - S1(-1)) / 2
    I1 = -(3 * t * t / 2 - t**3 / 6) / 2 + (S2(t - 1) - S2(-1) - S1(-1) * t) / 2
    P, Q = mpm.mpf(-1), t - 2
    return F0 - g0 * t + I1, g0 - X1, (P + Q) / 2 + mpm.sqrt((P - Q) ** 2 / 4 + eps**2)


def run_pair(eps, follower, mark=False, rtol="1e-12"):
    """e1/e2: the continuation of the planted cubic from t = 0 to t = 2; returns (record, result, exact (F, F', F'') at the end, t of the first accepted step whose F'' is off by E_NEAREST)"""
    mpm = mp()
    mpm.mp.dps = 30
    F0, g0 = mpm.mpf(1), mpm.mpf(1)
    co = pair_poly(eps)
    first = []

    def watch(kind, e, Y, x, rts):
        if kind == "step" and not first and abs(x - pair_exact(eps, E_ETA0 - e, F0, g0)[2]) > E_NEAREST:
            first.append(E_ETA0 - e)
    o, res = run_continuation(co, (E_ETA0, F0, g0), pair_exact(eps, 0, F0, g0)[2], 1, dps=30, rtol=rtol, eta_stop=str(E_ETA0 - 2), marks=(str(E_ETA0 - 1),) if mark else (), eta_cap=None,
                              curve=False, follower=follower, far=False, observer=watch)
    return o, res, pair_exact(eps, E_ETA0 - res["eta"], F0, g0), (first[0] if first else None)


E3_ETA = "1.5"
E3_KAPPA = "1e-3"
E3_D = "1"
E3_B = "10"
E3_END = "1.4"


def plant3_system():
    """e3: the planted equation of F' = eta/(2F) + D + B kappa, whose solutions cross kappa = 0 downward at a finite F''; returns the coefficient list of N_p and (G, X)"""
    return planted_flow_system(coef_fns(), B0=E3_B, D=E3_D)


def plant3_start(GX):
    """(eta, F, F', F'') at kappa = E3_KAPPA > 0 on eta = E3_ETA"""
    mpm = mp()
    mpm.mp.dps = 30
    eta = mpm.mpf(E3_ETA)
    F = mpm.sqrt(eta**2 + 1 + mpm.mpf(E3_KAPPA))
    return eta, F, GX[0](eta, F), GX[1](eta, F)


def plant3_truth(GX, eta_end=E3_END):
    """the first zero of kappa below the start and the state at eta_end, by mpmath's Taylor integrator of F' = G(eta, F) (no cubic, no roots)"""
    mpm = mp()
    mpm.mp.dps = 30
    G, X = GX
    eta0, F0, _, _ = plant3_start(GX)
    sol = mpm.odefun(lambda s, F: -G(eta0 - s, F), 0, F0)
    kap = lambda s: sol(s) ** 2 - (eta0 - s) ** 2 - 1
    lo, hi = mpm.mpf(0), mpm.mpf("1e-4")
    while kap(hi) > 0:
        lo, hi = hi, 2 * hi
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if kap(mid) > 0 else (lo, mid)
    s = (lo + hi) / 2
    ez, Fz = eta0 - s, sol(s)
    se = eta0 - mpm.mpf(eta_end)
    Fe = sol(se)
    return {"eta": ez, "F": Fz, "x": X(ez, Fz), "end": (mpm.mpf(eta_end), Fe, G(mpm.mpf(eta_end), Fe), X(mpm.mpf(eta_end), Fe))}


def relerr(a, b):
    mpm = mp()
    return abs(a - b) / max(abs(b), mpm.mpf(1))


def controls_follower(ctl, mut):
    """e1-e3 of 12.6: the rank follower, the gap bound and the crossings of kappa = 0.  The mutations rank-off, bound-off and far-off swap the follower under test"""
    mpm = mp()
    mpm.mp.dps = 30
    fol = mut if mut in ("rank-off", "bound-off") else "rank"
    eps = mpm.mpf(E_EPS)
    for _ in range(E_DIV):
        o, res, ex, first = run_pair(eps, "rank-off")
        if first is not None:
            break
        eps /= 10
    ctl.add("e1a:nearest-root-hops", first is not None and first >= 1 and abs(res["x"] - ex[2]) > E_NEAREST,
            f"eps={mpm.nstr(eps, 3)} first accepted state off by more than {E_NEAREST:g} at t={None if first is None else mpm.nstr(first, 6)}, |F''-exact| at t=2: {mpm.nstr(abs(res['x'] - ex[2]), 3)}")
    o, res, ex, first = run_pair(eps, fol)
    err = [relerr(res["Y"][0], ex[0]), relerr(res["Y"][1], ex[1]), relerr(res["x"], ex[2])]
    ctl.add("e1b:rank-continuity", o["label"] == "ETASTOP" and first is None and max(err) <= E_TOL,
            f"label={o['label']} |F,F',F''-exact|/max(|exact|,1)={' '.join(mpm.nstr(v, 3) for v in err)}(tol {E_TOL:.0e}) acc={o['acc']} rej={o['rej']} start_ratio={o['start_ratio']}")
    o, res, ex, _ = run_pair("0", fol, mark=True)
    t_end = E_ETA0 - res["eta"]
    ctl.add("e2:double-root", o["label"] == "UNDETERMINED" and abs(t_end - 1) <= 1e-6, f"label={o['label']} reason={o.get('reason')} t_end={mpm.nstr(t_end, 12)} acc={o['acc']}")
    o, res, ex, _ = run_pair("0", fol)
    ctl.out(f"observation e2 without the landing mark: label={o['label']} t_end={mpm.nstr(E_ETA0 - res['eta'], 8)} gap_rel={o['gap_rel']} at eta={o['gap_eta']} |F''-exact|={mpm.nstr(abs(res['x'] - ex[2]), 3)}")
    cop, GX = plant3_system()
    tr = plant3_truth(GX)
    eta, F, g, x = plant3_start(GX)
    d0 = mpm.mpf(E3_KAPPA) / eta
    o0, _ = run_continuation(cop, (eta, F, g), x, d0, dps=30, eta_stop=E3_END, marks=(), curve=True)
    o, res = run_continuation(cop, (eta, F, g), x, d0, dps=30, eta_stop=E3_END, marks=(), curve=True, follower=fol, far=mut != "far-off")
    fd = lambda e, Y, xr: ([GX[0](e, Y[0]), GX[1](e, Y[0])], GX[1](e, Y[0]), None)
    dres = continue_below(fd, eta, [F, g], d0, mpm.mpf(E3_END), dps=30, rtol="1e-14", stop=make_stop(True), marks=(), eta_cap=mpm.mpf("0.05"), x0=x)
    cr = o.get("cross") or []
    e_eta = abs(mpm.mpf(cr[0]["eta"]) - tr["eta"]) if cr else None
    e_x = relerr(mpm.mpf(cr[0]["x"]), tr["x"]) if cr and "x" in cr[0] else None
    end = tr["end"]
    e_end = [relerr(res["Y"][0], end[1]), relerr(res["Y"][1], end[2]), relerr(res["x"], end[3])] if o["label"] == "ETASTOP" else None
    ok = (len(cr) == 1 and e_eta is not None and e_eta <= E3_TOL and e_x is not None and e_x <= E3_TOL and o["label"] == dres["label"] == "ETASTOP"
          and e_end is not None and max(e_end) <= E3_TOL)
    f = lambda v: "-" if v is None else mpm.nstr(v, 3)
    ctl.add("e3:planted-regular-crossing", ok, f"label={o['label']} (direct {dres['label']}) crossings={len(cr)} |eta-eta_truth|={f(e_eta)} |F''-truth|={f(e_x)}(tol {E3_TOL:.0e}) "
            f"end |F,F',F''-truth|={' '.join(f(v) for v in e_end) if e_end else '-'} acc={o['acc']} rej={o['rej']}; the 12.1 rule labels it {o0['end_label']} ({o0.get('sub')})")


def run_controls(mut=None, out=print, only=None):
    """(a) #185's three points through the pipeline, (b) planted crossing and log end, (c) planted and real tangency, (d) planted end labels, (e) the follower of 12.6.
    Returns the failed names"""
    global COMPLEX_TOL
    mpm = mp()
    ctl = Ctl(out)
    co = coef_fns()
    if mut in FOLLOWER_MUTATIONS:
        only = ("e",)
    want = lambda n: (only is None and (n != "e" or mut is None)) or (only is not None and n in only)
    rule = "largest" if mut == "old-root" else None
    tm = MUT_CONT_SECONDS if mut else None
    p_of = (lambda e, g: g) if mut == "floor-p" else None
    saved_tol = COMPLEX_TOL
    if mut == "fold-blind":
        COMPLEX_TOL = 1e9
    flow_a1 = None
    try:
        for i, (fi, c, d_eta, yinf, ratio, F2) in enumerate(CTRL_185):
            if not want("a"):
                break
            ref = crate_xstar(fi, c)
            eta_k185 = None
            for tag, appr, nm in (("185", approach185, f"a{i + 1}"), ("offgrid", approach, f"a{i + 1}o")):
                j, x, st = appr(fi, c, ref)
                r1, r2, s1, s2 = classify_flow(co, mpm.mpf(ref), x, st, mut)
                cls, o, fail = judge(co, ref, s1, s2, mut)
                got = {"yinf": rel(o["yinf"], yinf), "ratio": abs(o["ratio"] - ratio) if "ratio" in o else 1, "F2": rel(o["F2"], F2)}
                tol = dict(TOL_185)
                if tag == "185":
                    eta_k185 = o["eta_kappa"]
                    got["d_eta"] = rel(o["eta_kappa"] - mpm.mpf(ref), d_eta)
                else:
                    got["d_eta"] = abs(o["eta_kappa"] - eta_k185) / max(1, mpm.mpf(ref))
                    tol["d_eta"] = GATE
                ok = cls == "crossing" and all(got[k] <= tol[k] for k in got)
                ctl.add(f"{nm}:({fi:g},{c:g}):{tag}-walk", ok, f"class={cls} fail={fail} " + " ".join(f"{k}={float(v):.2e}(tol {tol[k]:.0e})" for k, v in got.items())
                        + f" eta_k-eta*={mpm.nstr(o['eta_kappa'] - mpm.mpf(ref), 6)} yinf={mpm.nstr(o['yinf'], 7)} ratio={mpm.nstr(o.get('ratio', 0), 6)} F2={mpm.nstr(o['F2'], 10)}")
                if i == 0 and tag == "185":
                    flow_a1 = (r2, s2)
        if want("b"):
            for kind in ("cross", "log"):
                cls, o, fail, truth, cop, r2, s2 = planted_classify(kind, mut)
                if kind == "cross":
                    e_y, e_F = rel(o["yinf"], truth["yinf"]), rel(o["F2"], truth["F2"])
                    ok = cls == "crossing" and e_y <= TOL_PLANT and e_F <= TOL_PLANT
                    ctl.add("b1:planted-crossing", ok, f"class={cls} fail={fail} yinf/A-1={float(e_y):.2e} F2/F2_plant-1={float(e_F):.2e}(tol {TOL_PLANT:.0e}) ratio={mpm.nstr(o.get('ratio', 0), 6)}"
                            f" eta_k-eta_c={mpm.nstr(o['eta_kappa'] - truth['eta_c'], 3)} gate={mpm.nstr(o['gate'], 3)}")
                else:
                    e_F = rel(o["F2"], o["F2_plant"])
                    ok = cls == "other" and fail == ["y0"] and e_F <= TOL_PLANT
                    ctl.add("b2:planted-log-end", ok, f"class={cls} fail={fail} |y_end|/(c sqrt|kappa|)={mpm.nstr(o.get('ratio_logend', 0), 3)} F2/F2_plant-1={float(e_F):.2e}")
        if want("c"):
            mpm.mp.dps = 30
            cc = planted_poly("clairaut")
            C, F0 = mpm.mpf(1), mpm.mpf("0.3")
            ex = lambda e: (C * e**2 / 2 + C**3 * e / 3 + F0, C * e + C**3 / 3)
            o, res = run_continuation(cc, (0, F0, C**3 / 3), C, 1, rule=rule, dps=30, eta_stop="-3", marks=(), eta_cap=None, curve=False, t_max=tm)
            Fx, gx = ex(res["eta"])
            e = max(abs(res["Y"][0] - Fx), abs(res["Y"][1] - gx), abs(res["x"] - C))
            ctl.add("c1:planted-tangency", o["label"] == "ETASTOP" and e <= TOL_TANGENT, f"label={o['label']} eta_end={mpm.nstr(res['eta'], 6)} max|F,F',F''-exact|={float(e):.2e}(tol {TOL_TANGENT:.0e})"
                    f" min_root_gap={mpm.nstr(res['gap'][0], 3)} at eta={mpm.nstr(res['gap'][1], 6) if res['gap'][1] is not None else None} rej={res['rej']} complex={res['complex']}")
            if flow_a1 is not None:
                r2, s2 = flow_a1
                d0 = s2["kz"] / s2["eta_kappa"]
                dz = crate_dz(d0)
                o, res = run_continuation(co, r2["end"], s2["F2"], d0, rule=rule, capture=(dz,), t_max=tm)
                ok = o["end_label"] == "a3->0" and o.get("sub") == "vertical" and abs(mpm.mpf(o.get("p", 0)) - 3) <= P_TOL
                cap = res["caps"].get(dz)
                det = ""
                if cap is not None and "eta_e" in o:
                    kd = crate_end(cap, float(end_eta(o)) * (1 - 1e-6))
                    ce_ok = crate_agrees(kd, end_eta(o))
                    ok = ok and ce_ok
                    det = f" crate xstar={kd[2]!r} eta_e={o['eta_e']}"
                ctl.add("c2:real-tangency(1.5,3000)", ok, f"label={o['end_label']} sub={o.get('sub')} p={o.get('p')} eta_e={o.get('eta_e')} min_root_gap={o['gap_rel']} rej={o['rej']} complex={o['complex']}" + det)
        if want("d"):
            mpm.mp.dps = 30
            pl = planted_poly("floor")
            o, _ = run_continuation(planted_poly("clairaut"), (1, 1, mpm.mpf(1) + mpm.mpf(1) / 3), 1, 1, dps=30, curve=False, p_of=p_of)
            ctl.add("d1:planted-regular-crossing", o["end_label"] == "regular", f"label={o['end_label']} p_ratio={o.get('p_ratio')} p={o.get('p')}")
            o, _ = run_continuation(pl, (1, 0, 2), -2, 1, dps=30, curve=False, p_of=p_of)
            ctl.add("d2:planted-log-floor", o["end_label"] == "floor" and abs(mpm.mpf(o["p_ratio"]) - 1) <= 0.1, f"label={o['end_label']} p_ratio={o.get('p_ratio')} p={o.get('p')}")
            tp = planted_poly("turn")
            s2 = mpm.sqrt(2)
            for name, F1, want_lab in (("d3:planted-turn-on-curve", s2, "a3->0"), ("d4:planted-turn-off-curve", mpm.mpf(3), "turn")):
                s0 = mpm.mpf("0.5")
                eta_s = 1 + s0**2
                o, _ = run_continuation(tp, (eta_s, F1 + s0, 1 / (2 * s0)), -1 / (4 * s0**3), 1, dps=30, eta_stop="0.5", marks=(), eta_cap="0.05")
                e1 = abs(mpm.mpf(o.get("eta_e", 0)) - 1)
                e2 = abs(mpm.mpf(o.get("F_e", 0)) - F1)
                ctl.add(name, o["end_label"] == want_lab and e1 <= 1e-9 and e2 <= 1e-9, f"label={o['end_label']} sub={o.get('sub')} kappa_e={o.get('kappa_e')} |eta_e-1|={float(e1):.1e} |F_e-F1|={float(e2):.1e} p={o.get('p')}")
            cl = planted_poly("clairaut")
            F0z = mpm.mpf("0.05")
            o, _ = run_continuation(cl, (0, F0z, mpm.mpf(1) / 3), 1, 1, dps=30, eta_stop="-1", marks=(), eta_cap=None, curve=True)
            ez = -mpm.mpf(1) / 3 + mpm.sqrt(mpm.mpf(1) / 9 - 2 * F0z)
            ctl.add("d5:planted-F->0", o["end_label"] == "F->0" and abs(mpm.mpf(o["eta_zero"]) - ez) <= 1e-3, f"label={o['end_label']} eta_zero={o.get('eta_zero')} exact={mpm.nstr(ez, 8)}")
            fd = planted_poly("fold")
            o, _ = run_continuation(fd, (mpm.mpf("1.5"), 1, 1), 2 + mpm.sqrt(mpm.mpf("0.5")), 1, dps=30, eta_stop="0.5", marks=(), eta_cap=None, curve=False)
            ctl.add("d6:planted-fold", o["end_label"] == "fold" and abs(mpm.mpf(o["eta_end"]) - 1) <= FOLD_TOL, f"label={o['end_label']} eta_end={o['eta_end']} roots_rel={o.get('roots_rel')}")
        if want("e"):
            controls_follower(ctl, mut)
    finally:
        COMPLEX_TOL = saved_tol
    return [n for n, ok in ctl.rows if not ok]


# ---------------------------------------------------------------------------------------------------------------
# table and command line
# ---------------------------------------------------------------------------------------------------------------
def read_rows(paths):
    rows = {}
    for p in paths:
        for ln in open(p).read().splitlines():
            if ln.strip():
                r = json.loads(ln)
                rows[(float(r["fi"]), float(r["c"]))] = r
    return rows


def table(paths, records_path=RECORDS, out=print):
    """the markdown tables of the run: all records, the ten of #207, the counts.  Returns the number of rows missing"""
    recs = load_records(records_path)
    rows = read_rows(paths)
    keys = [(float(r["fi"]), float(r["c"][0] if isinstance(r["c"], list) else r["c"])) for r in recs]
    miss = [k for k in keys if k not in rows]
    done = [rows[k] for k in keys if k in rows]
    out(f"records {len(recs)}, rows {len(done)}, missing {len(miss)}")
    out("")
    out("| F_inf | C | eta* | class | y_inf | y_inf/(c sqrt(kz)) | F''/F''_lin | #207 | end | eta_e | F_e | checks |")
    out("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in done:
        co_ = r.get("cont") or {}
        chk = "" if "cont" not in r else ("".join(["r" if r["agree_rtol"] else "R", "-" if r["agree_crate"] is None else "c" if r["agree_crate"] else "C"]))
        yv = r.get("yinf")
        rt = r.get("ratio")
        cls = r["class"] + ("" if not r["fail"] else "(" + ",".join(r["fail"]) + ")")
        out(f"| {r['fi']:g} | {r['c']:g} | {r['xstar']:.15g} | {cls} | {float(yv):.6e} | {'' if rt is None else f'{float(rt):.7f}'} | {'' if 'F2_ratio' not in r else f'{float(r['F2_ratio']):.6f}'} | {r['label_207'] or ''} |"
            f" {co_.get('end_label', '')} | {co_.get('eta_e') or co_.get('eta_end') or ''} | {co_.get('F_e') or co_.get('F_end') or ''} | {chk} |" if yv is not None else f"| {r['fi']:g} | {r['c']:g} | {r['xstar']:.15g} | {cls} | | | | {r['label_207'] or ''} | | | | |")
    out("")
    from collections import Counter
    cc = Counter(r["class"] + ("/" + ",".join(r["fail"]) if r["fail"] else "") for r in done)
    out("classes: " + ", ".join(f"{k}: {v}" for k, v in sorted(cc.items())))
    cr = [r for r in done if r["class"] == "crossing"]
    if cr:
        wr = max(cr, key=lambda r: abs(float(r["ratio"]) - 1))
        wf = max(cr, key=lambda r: abs(float(r["F2_ratio"]) - 1))
        wd = max(cr, key=lambda r: float(r["d_h"]))
        out(f"worst |y_inf ratio - 1| = {abs(float(wr['ratio']) - 1):.3e} at ({wr['fi']:g},{wr['c']:g}); worst |F'' ratio - 1| = {abs(float(wf['F2_ratio']) - 1):.3e} at ({wf['fi']:g},{wf['c']:g});"
            f" worst step-halving {float(wd['d_h']):.3e} at ({wd['fi']:g},{wd['c']:g})")
        out(f"gate max {max(float(r['gate']) for r in cr):.3e}; N residual max {max(float(r['nres']) for r in cr):.3e}")
        ce_ = Counter(r["cont"]["end_label"] for r in cr if "cont" in r)
        out("continuation ends: " + ", ".join(f"{k}: {v}" for k, v in sorted(ce_.items())))
        bad = [r for r in cr if "cont" in r and not (r["agree_rtol"] and r["agree_crate"] is not False)]
        out(f"continuation checks failing: {len(bad)}" + "".join(f" ({r['fi']:g},{r['c']:g})" for r in bad))
        reg = [r for r in cr if "cont" in r and r["cont"]["end_label"] == "regular"]
        out("regular crossings of eta = 0: " + (", ".join(f"({r['fi']:g},{r['c']:g})" for r in reg) or "none"))
    out("")
    out("the ten records #207 read as a complex pair:")
    out("| F_inf | C | #207 | class | y_inf/(c sqrt(kz)) | end | eta_e |")
    out("|---|---|---|---|---|---|---|")
    for k, lab in COMPLEX_207.items():
        r = rows.get(k)
        if r is None:
            out(f"| {k[0]:g} | {k[1]:g} | {lab} | (not run) | | | |")
            continue
        co_ = r.get("cont") or {}
        out(f"| {k[0]:g} | {k[1]:g} | {lab} | {r['class']} | {'' if 'ratio' not in r else float(r['ratio']):} | {co_.get('end_label', '')} | {co_.get('eta_e') or co_.get('eta_end') or ''} |")
    return len(miss)


def order_categories(path):
    """{(F_inf, C): category} of the records the crate check at order 17 did not count as checked: the table of step 4 of conical_kappa_ends_order.py's output"""
    cat = {}
    for ln in open(path):
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if ln.lstrip().startswith("| ") and len(cells) == 8:
            try:
                cat[(float(cells[0]), float(cells[1]))] = cells[2]
            except ValueError:
                pass
    return cat


def table_amended(rec_paths, paths12, paths14, order_path, records_path=RECORDS, out=print):
    """part I, the table of the run of record as run (its step-4 labels are undetermined, 12.6), then part II, the tables of 12.8 for the 126 records: the branch and the crate check beside the
    first crossing of kappa = 0 at rtol 1e-12 and its agreement with rtol 1e-14, the mirror pairs counted once.  Returns the number of records with no row at rtol 1e-12"""
    from collections import Counter
    mpm = mp()
    mpm.mp.dps = 30
    recs = load_records(records_path)
    keys = [(float(r["fi"]), float(r["c"][0] if isinstance(r["c"], list) else r["c"])) for r in recs]
    rec, r12, r14 = read_rows(rec_paths), read_rows(paths12), read_rows(paths14)
    unchecked = order_categories(order_path)
    run = lambda r, rt: (((r or {}).get("amended") or {}).get("runs") or {}).get(rt)
    out("# Part I: the run of record, as run. Its step-4 labels (end, checks, continuation ends) are undetermined on all 126 (12.6); the class, the ratios and the ten of #207 stand\n")
    table(rec_paths, records_path, out)
    out("\n# Part II: the second label set (12.8)\n")
    out(f"records {len(keys)}, rows of the run of record {len(rec)}, rows at rtol 1e-12 {len(r12)}, rows at rtol 1e-14 {len(r14)}\n")
    out("| F_inf | C | step-4 label as run | branch of the run of record | crate check, order 17 | first crossing below eta_kappa | F'' there | F there | rtol 1e-14 below | relative difference | second label | mirror |")
    out("|---|---|---|---|---|---|---|---|---|---|---|---|")
    labels, branch, crate, diffs, miss = {}, Counter(), Counter(), [], []
    for k in keys:
        a, o12, o14 = rec.get(k), run(r12.get(k), "1e-12"), run(r14.get(k), "1e-14")
        br = {"vertical": "A", "transversal": "B"}.get(((a or {}).get("cont") or {}).get("sub"), "?")
        branch[br] += 1
        ck = unchecked.get(k) or ("checked" if (a or {}).get("crate_in") else "none: no a3->0 end")
        crate[ck] += 1
        c12 = ((o12 or {}).get("cross") or [None])[0]
        c14 = ((o14 or {}).get("cross") or [None])[0]
        detail = ""
        if o12 is None:
            lab = "not run"
        elif c12 is None:
            lab = "undetermined: no first crossing at rtol 1e-12"
        elif o14 is None:
            lab = "pending: rtol 1e-14 not yet run" if o12.get("bound_rej", 0) >= 1 else "crossing, rtol 1e-12 only (no gap-bound step, outside (a))"
        else:
            ok, detail = first_cross_agree(o12, o14)
            both = bool(c12 and c14)
            lab = f"crossing, confirmed at rtol 1e-14 ({detail})" if ok else f"undetermined: relative difference {detail} above the bar" if both else f"undetermined: {detail}"
            if both:
                diffs.append((float(detail), k))
            if not ok:
                miss.append((k, detail))
        labels[k] = lab
        mir = "mirrored by (2, %g)" % -k[1] if k[0] == -2.0 else "mirror of (-2, %g)" % -k[1] if k[0] == 2.0 else ""
        d12 = mpm.nstr(mpm.mpf(c12["below"]), 12) if c12 else ""
        out(f"| {k[0]:g} | {k[1]:g} | undetermined (a3->0 {((a or {}).get('cont') or {}).get('sub', '')}) | {br} | {ck} | {d12} | {mpm.nstr(mpm.mpf(c12['x']), 10) if c12 else ''} | "
            f"{mpm.nstr(mpm.mpf(c12['F']), 10) if c12 else ''} | {mpm.nstr(mpm.mpf(c14['below']), 12) if c14 else ''} | {detail if c12 and c14 else ''} | {lab} | {mir} |")
    out("")
    kind = lambda lab: lab.split(" (")[0].split(":")[0]
    out("second labels: " + ", ".join(f"{n} {v}" for n, v in sorted(Counter(kind(v) for v in labels.values()).items())))
    pairs = [k for k in keys if k[0] == 2.0 and (-2.0, -k[1]) in labels]
    once = Counter(kind(v) for k, v in labels.items() if k not in pairs)
    out(f"mirror pairs of F_inf = 2 with -2: {len(pairs)}; counting each pair once ({len(keys) - len(pairs)} records): " + ", ".join(f"{n} {v}" for n, v in sorted(once.items())))
    out("branch of the followed root in the run of record (A vertical end, B transversal end): " + ", ".join(f"{n} {v}" for n, v in sorted(branch.items())))
    out("crate check at order 17: " + ", ".join(f"{n} {v}" for n, v in sorted(crate.items(), key=lambda kv: -kv[1])))
    if diffs:
        w = max(diffs)
        out(f"first crossings compared at both tolerances: {len(diffs)}; largest relative difference {w[0]:.2e} at ({w[1][0]:g}, {w[1][1]:g}), against the bar {FIRST_CROSS_TOL:g}; misses {len(miss)}"
            + "".join(f" ({k[0]:g}, {k[1]:g}) {d}" for k, d in miss))
    cr = [k for k in keys if run(r12.get(k), "1e-12") and (run(r12.get(k), "1e-12").get("cross") or [None])[0]]
    if cr:
        ds = [mpm.mpf(run(r12[k], "1e-12")["cross"][0]["below"]) / mpm.mpf(r12[k]["eta_kappa"]) for k in cr]
        fs = [mpm.mpf(run(r12[k], "1e-12")["cross"][0]["x"]) for k in cr]
        out(f"first crossings at rtol 1e-12: {len(cr)} of {len(keys)}; F'' there {mpm.nstr(min(fs), 6)} ... {mpm.nstr(max(fs), 6)}; distance below eta_kappa over eta_kappa {mpm.nstr(min(ds), 4)} ... {mpm.nstr(max(ds), 4)}")
    cls = Counter(r["class"] for r in rec.values())
    out("class of the run of record, " + ", ".join(f"{n} {v}" for n, v in sorted(cls.items())) + f"; the mirror pairs counted once ({len(keys) - len(pairs)} records): "
        + ", ".join(f"{n} {sum(1 for k, r in rec.items() if r['class'] == n and k not in pairs)}" for n in sorted(cls)))
    ten = [k for k in COMPLEX_207 if k in rec]
    out(f"the ten records of #207: {len(ten)}, of which {sum(1 for k in ten if k in pairs)} is the mirror of a record also in the ten (counted once: {len(ten) - sum(1 for k in ten if k in pairs)} distinct); classes " + ", ".join(f"{n} {sum(1 for k in ten if rec[k]['class'] == n)}" for n in sorted({rec[k]['class'] for k in ten})))
    runs12 = [run(r12.get(k), "1e-12") for k in keys if run(r12.get(k), "1e-12")]
    out("ends of the runs at rtol 1e-12 (printed, labeled undetermined): " + ", ".join(f"{n} {v}" for n, v in sorted(Counter(o["end_label"] for o in runs12).items()))
        + "; crossings of kappa = 0 per run: " + ", ".join(f"{n} runs with {m}" for m, n in sorted(Counter(len(o.get("cross") or []) for o in runs12).items()))
        + "; regular crossings of eta = 0: " + (", ".join(f"({k[0]:g}, {k[1]:g})" for k in keys if (run(r12.get(k), "1e-12") or {}).get("end_label") == "regular") or "none"))
    t12 = sum(o["t"] for o in runs12)
    runs14 = [run(r14.get(k), "1e-14") for k in keys if run(r14.get(k), "1e-14")]
    out(f"sum of the run times in the rows: rtol 1e-12 on {len(runs12)} records {t12 / 3600:.2f} h; rtol 1e-14 on {len(runs14)} records {sum(o['t'] for o in runs14) / 3600:.2f} h")
    return len([k for k in keys if k not in r12])


def main(argv):
    opts = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            opts[k] = v if _ else True
    mut = opts.get("mutate")
    if mut and mut not in MUTATIONS + ("none",):
        print("unknown mutation", mut, MUTATIONS)
        return 2
    mut = None if mut == "none" else mut
    if "select" in opts:
        sel = select_records(os.path.expanduser(opts["select"]))
        json.dump(sel, open(opts.get("records") or RECORDS, "w"), indent=0)
        from collections import Counter
        cnt = Counter(r["fi"] for r in sel["records"])
        print(f"grid points {sel['grid_points']}, scan records {sel['scan_records']}, a3->0 records {len(sel['records'])}")
        print("per F_inf: " + ", ".join(f"{k:g}: {v}" for k, v in sorted(cnt.items(), key=lambda kv: (abs(kv[0]), kv[0]))))
        return 0
    if "controls" in opts:
        only = opts["only"].split(",") if isinstance(opts.get("only"), str) else None
        bad = run_controls(mut, out=lambda s: print(s, flush=True), only=only)
        print(f"controls failing: {len(bad)}" + (": " + ", ".join(bad) if bad else "") + (f"  (mutation {mut})" if mut else ""))
        return 1 if bad else 0
    if "mutations" in opts:
        silent = []
        fired_all = True
        for m in MUTATIONS:
            bad = run_controls(m, out=silent.append, only=MUTATION_TARGETS[m])
            print(f"mutation {m}: fires {len(bad)} controls: {', '.join(bad) if bad else 'NONE'}", flush=True)
            fired_all = fired_all and bool(bad)
        return 0 if fired_all else 1
    if "table-amended" in opts:
        sp = lambda key: [p for p in (opts.get(key) or "").split(",") if p]
        return 1 if table_amended(sp("table-amended"), sp("rows12"), sp("rows14"), opts["order-output"], opts.get("records") or RECORDS) else 0
    if "table" in opts:
        paths = [p for p in opts["table"].split(",") if p]
        return 1 if table(paths, opts.get("records") or RECORDS) else 0
    if "crate-pass" in opts:
        sink = open(opts["out"], "a") if opts.get("out") else None
        lines = crate_pass([p for p in opts["crate-pass"].split(",") if p], int(opts["order"]) if opts.get("order") else None, opts.get("start", "dz"),
                           opts.get("crate-mutate"), out=lambda t: print(t, flush=True), sink=sink)
        from collections import Counter
        print("outcomes:", dict(Counter((l["outcome"], l["agree"]) for l in lines)))
        return 0
    if "run" in opts:
        recs = load_records(opts.get("records") or RECORDS)
        lo, hi = (int(v) if v else d for v, d in zip((opts.get("range") or ":").split(":"), (0, len(recs))))
        only = None
        if isinstance(opts.get("only"), str):
            only = {tuple(float(t) for t in p.split(":")) for p in opts["only"].split(",")}
        done = set(read_rows([opts["run"]]).keys()) if os.path.exists(opts["run"]) else set()
        fails = 0
        for i, r in enumerate(recs[lo:hi], lo):
            k = (float(r["fi"]), float(r["c"][0] if isinstance(r["c"], list) else r["c"]))
            if k in done or (only is not None and k not in only):
                continue
            if opts.get("follower") == "rank":
                row = process_record_amended(r, t_max=float(opts.get("t-max", 3600)), rtols=tuple(opts.get("rtols", ",".join(AMEND_RTOLS)).split(",")),
                                             stop_cross="stop-cross" in opts)
            else:
                row = process_record(r, mut=mut, do_continue="no-continue" not in opts, t_max=float(opts.get("t-max", 3600)))
            row["index"] = i
            with open(opts["run"], "a") as fh:
                fh.write(json.dumps(row) + "\n")
            am = row.get("amended")
            print(i, k, row["class"], row["fail"], row.get("ratio"), (row.get("cont") or {}).get("end_label") if am is None else
                  f"amended {[o['end_label'] for o in am['runs'].values()]} agree {am['agree']} {am['agree_d']} {am['t']} s "
                  f"cross {[[c['below'][:12] for c in o.get('cross', []) if not c['up']] for o in am['runs'].values()]} bound_rej {[o['bound_rej'] for o in am['runs'].values()]}", flush=True)
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
