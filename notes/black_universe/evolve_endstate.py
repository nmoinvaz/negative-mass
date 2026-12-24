#!/usr/bin/env python3
"""The end state on the A > A* side of #217's black universes (#241). Design and criteria: evolve_endstate.md.

    evolve_endstate.py controls --raw=DIR [--only=S1,S2,K0,K1,K2,K3,R0,R1,P1,P2,P3,P4,P5,V1]  the controls
    evolve_endstate.py controls --raw=DIR --mutate=NAME                             the check that NAME must fail (exit 1)
    evolve_endstate.py planted --raw=DIR                                            the planted member column by column (design 8.4)
    evolve_endstate.py pilot --raw=DIR                                              c = -1, h = 0.0025, A - A* = 1e-4, at most 4 h
    evolve_endstate.py runs --raw=DIR                                               every case of the design, one after another
    evolve_endstate.py case --c=C --h=H --dA=D --raw=DIR                            one case
    evolve_endstate.py record --raw=DIR                                             controls, then the tables and verdicts
    evolve_endstate.py gauge --raw=DIR [--mutate=pot101]                            what delta-hat of another h changes (no check)
    evolve_endstate.py xinterp --raw=DIR                                            M on matched rays, linear against cubic (design 8.6)
    evolve_endstate.py reorder --raw=DIR                                            post hoc, gates nothing: the finest runs, one sum reordered

DIR holds the extracted perturbations, rho*, and the recorded columns; a stored product is reused. #217's thresholds A*_h are read from
--raw217=DIR (default ../../../negative-mass-raw/I217-mac/runs). evolve.py, evolve_potential.py, dn.py and planted_family.py are imported
unchanged. Exit status 1 when a check fails.
"""
import contextlib
import copy
import hashlib
import inspect
import json
import math
import os
import sys
import time
import types

import numba as nb
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_evolution"))
import evolve as ev                 # noqa: E402
import evolve_potential as ep       # noqa: E402

_argv, sys.argv = sys.argv, sys.argv[:1]     # planted_family.py reads sys.argv at import
import planted_family as pf         # noqa: E402

sys.argv = _argv

SQ2 = math.sqrt(2.0)
RC = 1.0                                    # rho at the corner x+ = x- = 0
EPS = np.array([-1.0])
RCUT, RMAX = 0.05, 1e5
XM, XP = 25.0, 120.0                        # extents in x- and x+
XDELTA, YEXT, TMIN = 145.0, 2e-4, 6.0       # extraction of the perturbation
RAY_END = 300.0                             # every ray is solved to x = +-RAY_END whatever its extent is
X217, X217_EXTRACT = 50.0, 75.0             # #217's own extents: its runs and its extraction
FIT = (3e-4, 3e-2)                          # rho - rho_h range of the continuation fit
TOL = 1e-3
SLICES = (40.0, 80.0, 119.5)
RECORD = (6.0, 8.0, 10.0, 14.142135, 20.0, 21.213203, 28.284271, 40.0, 60.0, 80.0, 100.0, 119.5)
MEMBERS = (-1.5, -1.0)
DAS = (1e-5, 1e-4, 1e-3)
FINE = {-1.5: (0.01, 0.005), -1.0: (0.005, 0.0025)}      # the two finest h of P1, R1 and the runs of record (design 8.4)
P1_COLS = {-1.5: ((6.0, 7.25, 8.0, 8.25), (7.25, 8.25)), -1.0: ((6.0, 8.0), (6.0, 8.0))}     # P1's columns x+, and its static pair
RMAXC = {-1.0: 6.2}                           # largest r to which the planted member meets TOL at both FINE h (design 8.4)
ORDER_H = {-1.0: 0.01}                        # a third h for the order of a verdict's cells above RMAXC (design 8.5)
ORDER = (2.0 ** 1.75, 2.0 ** 2.25)            # #39's band for the ratio of differences
BANDS = ((0.0, 8.0), (8.0, 14.0), (14.0, 20.0), (20.0, 25.0))
CONT_JUMP = 1.0                             # cont_jump: a jump of this times delta-hat(rho_h) behind rho_h
MUTATIONS = dict(Kpot="S1", yext="K0", shift="K1", nolnk="K2", cont_jump="K3", gauge217="R0", Vp_sign="R1", pot101="P1", b1="P2", beta0="P3", match_x="P4", order1="P5", noguard="V1", unknown_inf="V1", seqbound="V1", mbK="S2", onepiece="S2", noclamp="S2", nolimit="S2")

ARGS = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
MUT = ARGS.get("mutate")
RAW = ARGS.get("raw")
RAW217 = ARGS.get("raw217", os.path.join(HERE, "..", "..", "..", "negative-mass-raw", "I217-mac", "runs"))
SHA = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:12]
DEADLINE = None


def mut(name):
    return MUT == name


def say(text):
    print(text, flush=True)


def save(path, **arrays):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path[:-4] + ".tmp.npz"
    np.savez_compressed(tmp, **arrays)
    os.replace(tmp, path)


def a_star(c, h):
    s = json.load(open(os.path.join(RAW217, f"c{c:g}_h{h:g}", "summary.json")))
    return 0.5 * (s["lo"] + s["hi"])


_tortoise = ev.tortoise_rho


def fixed_end(mem, rho_c, xs):
    """evolve.tortoise_rho, integrating both sides to x = +-RAY_END: DOP853 clips its last step at the end of a ray, so the values there
    depend on where the ray ends."""
    xs = np.asarray(xs, float)
    end = RAY_END / SQ2
    if np.abs(xs).max() >= end:
        raise ValueError("a ray reaches past RAY_END")
    out = _tortoise(mem, rho_c, np.append(xs.ravel(), [end, -end]))
    return tuple(a[:-2].reshape(xs.shape) for a in out)


ev.tortoise_rho = fixed_end                 # evolve.py's ray builders look it up by this name


@contextlib.contextmanager
def as217():
    """#217's own side: its rays end where its extents end"""
    prev = ev.tortoise_rho
    ev.tortoise_rho = _tortoise
    try:
        yield
    finally:
        ev.tortoise_rho = prev


def delta(c, h, X=XDELTA, Y=YEXT, own=False):
    """#217's perturbation (dR on x- = 0, dL on x+ = 0), arrays (3, K + 1) by offset from the corner. own: exactly as #217 computed it."""
    if own:
        X = X217_EXTRACT
    path = os.path.join(RAW, "delta", f"c{c:g}_h{h:g}_X{X:g}_Y{Y:g}_{'own' if own else f'end{RAY_END:g}'}.npz")
    if not os.path.exists(path):
        t0 = time.time()
        with as217() if own else contextlib.nullcontext():
            dR, dL, info = ev.extract_mode(ep.Member(c), RC, h, X, Y, TMIN)
        save(path, dR=dR, dL=dL, info=json.dumps(info), sha=SHA)
        say(f"delta c = {c:g}, h = {h:g}, X = {X:g}, Y = {Y:g}{', as #217' if own else ''}: t_s = {info['t_s']:.3f}, K = {info['K']}, "
            f"{time.time() - t0:.0f} s")
    z = np.load(path)
    return z["dR"], z["dL"]


def rays217(mem, c, h, amp):
    """#217's own initial data: its perturbation on its rays to x = X217, none of it through fixed_end"""
    dR, dL = delta(c, h, own=True)
    with as217():
        return ev.mode_rays(mem, RC, int(round(X217 / h)), h, amp, dR, dL)


# --------------------------------------------------------------------------------------------------------------------
# data and sweep
# --------------------------------------------------------------------------------------------------------------------
class Data:
    """Member mem plus amp times the perturbation on the two rays, in the gauge whose ingoing ray ends at rho_t = rho_h + shift.
    The gauge relabels x- only: rho = rho_tort + shift (RC - rho_tort)/(RC - rho_h), f = f_tort - ln k."""

    def __init__(self, mem, h, Np, Nm, amp=0.0, pert=None, deg=3, jump=0.0):
        self.mem, self.h, self.Np, self.Nm, self.amp = mem, h, Np, Nm, amp
        self.deg, self.jump = deg, jump
        self.Sp = ev.member_rays(mem, RC, Np, h).Sp
        self.rho_s, _, self.f_s = ev.tortoise_rho(mem, RC, -(np.arange(Nm + 1) * h) / SQ2)
        self.dL = None
        if pert is not None:
            dR, dL = pert
            self.Sp = self.Sp + amp * dR[:, :Np + 1]
            M = dL.shape[1] - 1
            far = ev.tortoise_rho(mem, RC, -(np.arange(M + 1) * h) / SQ2)[0]
            node = np.concatenate([self.rho_s, far[Nm + 1:]]) if M > Nm else self.rho_s[:M + 1]
            flat = np.where(np.diff(node) >= 0)[0]           # nodes closer to rho_h than one ulp
            self.node = node[:flat[0] + 1] if len(flat) else node
            self.dL = dL[:, :len(self.node)]
            z = self.node - mem.rh
            sel = (z > FIT[0]) & (z < FIT[1])
            self.poly = [np.polyfit(z[sel], self.dL[q, sel], deg) for q in range(3)]

    def pert_left(self, q, rho):
        """the perturbation on the ingoing ray as a function of rho, continued below rho_h by the polynomial"""
        out = np.interp(rho, self.node[::-1], self.dL[q, ::-1])
        z = rho - self.mem.rh
        low = z < 0
        out[low] = self.dL[q, -1] * (1.0 + self.jump) + np.polyval(self.poly[q], z[low]) - np.polyval(self.poly[q], 0.0)
        return out

    def rays(self, rho_t, nolnk=False):
        mem = self.mem
        shift = rho_t - mem.rh
        k = (RC - rho_t) / (RC - mem.rh)
        rho = self.rho_s + shift * (RC - self.rho_s) / (RC - mem.rh)
        L = np.array([mem.R(rho), self.f_s - math.log(k), mem.phi(rho)])
        if self.dL is not None:
            for q in range(3):
                L[q] += self.amp * self.pert_left(q, rho)
        R0 = np.ascontiguousarray(self.Sp.copy())
        R0[1] -= math.log(k)
        if nolnk:
            R0[1] += math.log(k)
            L[1] += math.log(k)
        return R0, L, k


@nb.njit
def cut(new, dnew, rmax):
    for i in range(new.shape[1]):
        if not dnew[i] and new[0, i] > rmax:
            dnew[i:] = 1
            return i
    return -1


def sweep(R0, L, h, par):
    """yields (j, row j - 1, row j, their dead masks, the column of the r > RMAX cut or -1)"""
    row = R0.copy()
    new = np.empty_like(row)
    dead = np.zeros(row.shape[1], np.uint8)
    dnew = np.zeros(row.shape[1], np.uint8)
    for j in range(1, L.shape[1]):
        new[:, 0] = L[:, j]
        dnew[0] = 0
        ev.row_step(row, new, dead, dnew, h, h, par, EPS, RCUT, 1e300, 1)
        icut = cut(new, dnew, RMAX)
        yield j, row, new, dead, dnew, icut
        row, new = new, row
        dead, dnew = dnew, dead


def params(mem, kernel_mut=None):
    par = ev.params(mem)
    if kernel_mut == "Vp_sign":
        par[10] = -1.0
    if kernel_mut == "pot101":
        par[6] *= 1.01
        par[7] *= 1.01
    return par


# --------------------------------------------------------------------------------------------------------------------
# rho* and the recorded columns
# --------------------------------------------------------------------------------------------------------------------
def escapes(data, rho_t, par):
    """True when some row ends by r -> infinity: rho_t is too low."""
    R0, L, _ = data.rays(rho_t)
    for j, row, new, dead, dnew, icut in sweep(R0, L, data.h, par):
        if dnew[-1]:
            i = int(np.argmax(dnew))
            if icut < 0 and not new[0, i - 1] > 10.0:
                raise RuntimeError(f"the row x- = {j * data.h:g} ended at x+ = {i * data.h:g} with r = {new[0, i - 1]:g}, not by escape")
            return True
    return False


def bisect_rho(data, par, label):
    rh = data.mem.rh
    lo, hi = rh - 1e-2, rh + 100.0 * abs(data.amp)
    while not escapes(data, lo, par):
        lo = rh - 2.0 * (rh - lo)
        if rh - lo > 0.2:
            raise RuntimeError(f"{label}: no lower end of the bracket")
        say(f"{label}: lower end moved to rho_h - {rh - lo:g}")
    while escapes(data, hi, par):
        hi = rh + 2.0 * (hi - rh)
        if hi - rh > 0.5:
            raise RuntimeError(f"{label}: no upper end of the bracket")
        say(f"{label}: upper end moved to rho_h + {hi - rh:g}")
    t0, n = time.time(), 0
    while n < 60:
        mid = 0.5 * (lo + hi)
        if not lo < mid < hi:
            break
        if escapes(data, mid, par):
            lo = mid
        else:
            hi = mid
        n += 1
        if n % 8 == 0:
            say(f"{label}: {n} steps, rho_t - rho_h = {hi - rh:.12g}, width {hi - lo:.1e}, {time.time() - t0:.0f} s")
        if DEADLINE and time.time() > DEADLINE:
            raise SystemExit(f"stop: the pilot's wall-time limit passed in the bisection of {label}")
    return hi, lo, n, time.time() - t0


def record(data, rho_t, xs, par, nolnk=False):
    """Cell values r, f, phi, r+, r- on the columns, and node values for the constraint. Column i is the cell between x+ = (i-1)h and ih."""
    h, Nm = data.h, data.Nm
    R0, L, k = data.rays(rho_t, nolnk)
    idx = [int(round(x / h)) for x in xs if int(round(x / h)) <= data.Np]
    cols = np.full((len(idx), 5, Nm), np.nan)
    nodes = np.full((len(idx), 3, Nm + 1), np.nan)
    nodes[:, :, 0] = R0[:, idx].T
    gone = [False] * len(idx)
    phi = [np.inf, -np.inf]
    for j, row, new, dead, dnew, icut in sweep(R0, L, h, par):
        live = dnew == 0
        phi = [min(phi[0], float(new[2][live].min())), max(phi[1], float(new[2][live].max()))]
        for n, i in enumerate(idx):
            if dnew[i] or dnew[i - 1] or dead[i] or dead[i - 1]:
                gone[n] = True
                continue
            if gone[n]:
                raise RuntimeError(f"column x+ = {i * h:g} is alive again at x- = {j * h:g}")
            nodes[n, :, j] = new[:, i]
            a, b, c, d = row[:, i - 1], row[:, i], new[:, i - 1], new[:, i]
            v = cols[n, :, j - 1]
            v[:3] = 0.25 * (a + b + c + d)
            v[3] = (b[0] - a[0] + d[0] - c[0]) / (2 * h)
            v[4] = (c[0] - a[0] + d[0] - b[0]) / (2 * h)
            if not (np.isfinite(v).all() and math.isfinite(0.5 * v[0] * (1 + 2 * math.exp(v[1]) * v[3] * v[4]))):
                raise RuntimeError(f"column x+ = {i * h:g} is not finite at x- = {j * h:g}")
    return dict(cols=cols, nodes=nodes, xp=np.array([(i - 0.5) * h for i in idx]), want=np.array(xs[:len(idx)]), h=h, k=k,
                rho_t=rho_t, shift=rho_t - data.mem.rh, phi=np.array(phi))


def delta_on_grid(c, h_delta, h):
    """delta-hat extracted at h_delta, read at the offsets of grid h"""
    pert = delta(c, h_delta)
    if h_delta == h:
        return pert
    out = []
    for a in pert:
        x = np.arange(a.shape[1]) * h_delta
        out.append(np.array([np.interp(np.arange(int(x[-1] / h) + 1) * h, x, row) for row in a]))
    return out


def case_data(c, h, dA, deg=3, jump=0.0, Xp=XP, Xm=XM, h_delta=None):
    mem = ep.Member(c)
    return Data(mem, h, int(round(Xp / h)), int(round(Xm / h)), a_star(c, h) + dA, delta_on_grid(c, h_delta or h, h), deg, jump)


def case_name(c, h, dA, deg=3, jump=0.0, h_delta=None, kernel_mut=None):
    return (f"c{c:g}_h{h:g}_dA{dA:g}_deg{deg}" + (f"_jump{jump:g}" if jump else "")
            + (f"_delta{h_delta:g}" if h_delta not in (None, h) else "") + (f"_{kernel_mut}" if kernel_mut else ""))


def case(c, h, dA, deg=3, jump=0.0, h_delta=None, kernel_mut=None):
    """rho* and the columns of one case, stored."""
    name = case_name(c, h, dA, deg, jump, h_delta, kernel_mut)
    cpath = os.path.join(RAW, "cols", name + ".npz")
    if os.path.exists(cpath):
        return dict(np.load(cpath))
    data = case_data(c, h, dA, deg, jump, h_delta=h_delta)
    par = params(data.mem, kernel_mut)
    rpath = os.path.join(RAW, "rho", name + ".json")
    if os.path.exists(rpath):
        r = json.load(open(rpath))
    else:
        rho_t, lo, n, secs = bisect_rho(data, par, name)
        r = dict(rho_t=rho_t, lo=lo, shift=rho_t - data.mem.rh, steps=n, secs=round(secs, 1), amp=data.amp, sha=SHA)
        os.makedirs(os.path.dirname(rpath), exist_ok=True)
        json.dump(r, open(rpath, "w"), indent=1)
    say(f"{name}: A = {data.amp!r}, rho_t - rho_h = {r['shift']:.12g} after {r['steps']} steps, {r['secs']} s")
    t0 = time.time()
    out = record(data, r["rho_t"], RECORD, par)
    out.update(c=c, dA=dA, amp=data.amp, sha=SHA)
    save(cpath, **out)
    say(f"{name}: recorded, phi in [{out['phi'][0]:.5f}, {out['phi'][1]:.5f}], {time.time() - t0:.0f} s")
    return dict(np.load(cpath))


def all_cases():
    out = [(c, h, 1e-4) for h in (0.02, 0.01) for c in MEMBERS]
    out += [(c, h, dA) for c in MEMBERS for h in FINE[c] for dA in DAS]
    out += [(c, h, dA) for c, h in ORDER_H.items() for dA in DAS]
    return sorted(dict.fromkeys(out), key=lambda t: -t[1])


# --------------------------------------------------------------------------------------------------------------------
# columns and candidates
# --------------------------------------------------------------------------------------------------------------------
class Column:
    """one ingoing ray: its values up to the cut, the minimum of r (a parabola through the three lowest cells) and the side of each cell"""

    def __init__(self, out, n):
        r = out["cols"][n, 0]
        bad = np.where(~np.isfinite(r))[0]
        m = int(bad[0]) if len(bad) else len(r)
        h = float(out["h"])
        self.h, self.xp, self.want = h, float(out["xp"][n]), float(out["want"][n])
        self.xm = (np.arange(m) + 0.5) * h
        self.r, self.f, self.phi, self.rp, self.rm = (out["cols"][n, q, :m] for q in range(5))
        self.M = 0.5 * self.r * (1 + 2 * np.exp(self.f) * self.rp * self.rm)
        j = int(np.argmin(self.r))
        self.inner = 0 < j < m - 1
        if self.inner:
            a, b, c = self.r[j - 1], self.r[j], self.r[j + 1]
            self.x_min = self.xm[j] + 0.5 * h * (a - c) / (a - 2 * b + c)
            self.r_min = b - (a - c) ** 2 / (8 * (a - 2 * b + c))
        else:
            self.x_min = math.inf if j == m - 1 else -math.inf
            self.r_min = float(self.r[j])
        self.side = np.where(self.xm < self.x_min, 1.0, -1.0)

    def upto(self, rmax):
        return self.only(self.r <= rmax)

    def only(self, keep):
        """the same column with only the cells in keep; min r and whether it is inside stay the whole column's"""
        out = copy.copy(self)
        for name in ("xm", "r", "f", "phi", "rp", "rm", "M", "side"):
            setattr(out, name, getattr(self, name)[keep])
        return out


def columns(out, wants):
    by = {round(float(w), 4): n for n, w in enumerate(out["want"])}
    return [Column(out, by[round(w, 4)]) for w in wants]


# a difference of inf is known to be at least 1 (the two differ); nan is one that could not be taken
def unknown():
    return math.inf if mut("unknown_inf") else math.nan


def largest(values):
    """the largest of the differences; nan when one of them is"""
    values = list(values)
    return math.nan if any(math.isnan(v) for v in values) else max(values)


def least(fit, rtol=0.0):
    """the smallest d < 1 at which fit(d) is not None, for a fit that stays feasible as d grows: (d, fit(d)), or (inf, nan) when there is none"""
    top = 1.0 - 1e-12
    if fit(top) is None:
        return math.inf, math.nan
    lo, hi = 0.0, top
    for _ in range(100):
        if hi - lo <= rtol * hi:
            break
        mid = 0.5 * (lo + hi)
        if fit(mid) is None:
            lo = mid
        else:
            hi = mid
    return hi, fit(hi)


def p_range(M, base, g, d):
    """the ends of the interval of p with |M/(base + p g) - 1| <= d at every cell, M > 0; empty when the first is above the second"""
    lo, hi = M / (1 + d) - base, M / (1 - d) - base
    pos, neg, zero = g > 0, g < 0, g == 0
    if np.any(lo[zero] > 0) or np.any(hi[zero] < 0):
        return math.inf, -math.inf
    return (max(np.max(lo[pos] / g[pos], initial=-np.inf), np.max(hi[neg] / g[neg], initial=-np.inf)),
            min(np.min(hi[pos] / g[pos], initial=np.inf), np.min(lo[neg] / g[neg], initial=np.inf)))


def minimax(M, base, g):
    """min over p of max |M/(base + p g) - 1|, for M > 0; (inf, nan) when no p gives a value below 1, (unknown, nan) when no fit can be made"""
    if not (len(M) and np.isfinite(M).all() and np.isfinite(base).all() and np.isfinite(g).all() and np.all(M > 0)):
        return unknown(), math.nan

    def fit(d):
        a, b = p_range(M, base, g, d)
        return 0.5 * (a + b) if a <= b else None

    return least(fit)


def psi(t):
    return np.arccos(t) + 2 * t * np.sqrt(1 - t * t)


def f_b(c, r, s, t):
    """2 M/r of the family with throat b at radius r on side s, for t = b/r <= 1:
    t^2 - c r^2 (1 - t^2) (1 - (2 s/pi)(arccos t + t sqrt(1 - t^2)))"""
    if mut("mbK"):
        s = -s
    w = np.sqrt(np.maximum(1 - t * t, 0))
    small = t ** 3 * (2 / 3 + t * t * (1 / 5 + t * t * (3 / 28 + t * t * 5 / 72)))      # arcsin t - t w cancels near 0
    q = np.where(s > 0, (2 / math.pi) * np.where(t < 0.02, small, np.arcsin(t) - t * w), 1 + (2 / math.pi) * (np.arccos(t) + t * w))
    return t * t - c * r * r * w * w * q


def m_b(mem, r, side, b):
    """[BF06]'s family with throat b: r = b sqrt(1 + rho^2), F = A + 1/b^2 - 1; r/2 for r below b"""
    return 0.5 * r * f_b(mem.c, r, side, np.minimum(b / r, 1.0))


def halve(below, lo, hi):
    """by bisection, cell by cell, where below(t) turns from True to False in [lo, hi]"""
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        low = below(mid)
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return 0.5 * (lo + hi)


def pieces(c, r, s):
    """per cell, the ends in t = b/r of at most three pieces of (0, 1] on which f_b is monotone. d f_b/dt = 2 t g(t) with
    g = 1 + c r^2 (1 - (2 s/pi) psi(t)), and psi rises to t = 1/2 and falls after it: g has at most one root on each side"""
    def g(t):
        return 1 + c * r * r * (1 - (2 * s / math.pi) * psi(t))

    zero, half, one = np.zeros_like(r), np.full_like(r, 0.5), np.ones_like(r)
    roots = []
    for lo, hi in ((zero, half), (half, one)):
        up = g(lo) < 0
        roots.append(np.where(g(lo) * g(hi) < 0, halve(lambda t: (g(t) < 0) == up, lo, hi), hi))
    if mut("onepiece"):
        roots = [one, one]
    return [zero, roots[0], roots[1], one]


def common_b(c, r, s, ends, ylo, yhi, bmax=math.inf):
    """a b <= bmax at which ylo <= f_b <= yhi at every cell, or None: each cell's b form at most one interval per monotone piece, and one from r
    on, where f_b = 1"""
    starts, stops = [], []
    for p, q in zip(ends[:-1], ends[1:]):
        sign = np.where(f_b(c, r, s, q) >= f_b(c, r, s, p), 1.0, -1.0)
        lo, hi = np.where(sign > 0, ylo, -yhi), np.where(sign > 0, yhi, -ylo)
        at_p, at_q = sign * f_b(c, r, s, p), sign * f_b(c, r, s, q)
        meets = (at_q >= lo) & (at_p <= hi)
        a = np.where(at_p >= lo, p, halve(lambda t: sign * f_b(c, r, s, t) < lo, p, q))
        b = np.where(at_q <= hi, q, halve(lambda t: sign * f_b(c, r, s, t) <= hi, p, q))
        keep = meets & (b > a)
        starts.append((r * a)[keep])
        stops.append((r * b)[keep])
    above = (ylo <= 1) & (yhi >= 1) & (not mut("noclamp"))
    starts.append(r[above])
    stops.append(np.full(int(above.sum()), np.inf))
    starts, stops = np.concatenate(starts), np.concatenate(stops)
    stops = np.minimum(stops, bmax)
    keep = stops > starts
    starts, stops = starts[keep], stops[keep]
    pos = np.concatenate([stops, starts])
    step = np.concatenate([np.full(len(stops), -1), np.full(len(starts), 1)])
    order = np.lexsort((step, pos))
    hit = np.flatnonzero(np.cumsum(step[order]) == len(r))
    if not len(hit):
        return None
    a, b = pos[order][hit[0]], pos[order][hit[0] + 1]
    return 0.5 * (a + b) if math.isfinite(b) else a


def rel(M, ref):
    """max |M/ref - 1|; inf where ref is 0 and M is not; nan without a cell; unknown for a value or a quotient that is not finite, and for 0/0"""
    if len(M) == 0:
        return math.nan
    if not (np.isfinite(M).all() and np.isfinite(ref).all()):
        return unknown()
    zero = ref == 0
    with np.errstate(over="ignore"):
        d = np.abs(M[~zero] / ref[~zero] - 1)
    if not (np.isfinite(d).all() and np.all(M[zero] != 0)):
        return unknown()
    return math.inf if zero.any() else float(np.max(d))


def fit_b(mem, col, bmax=math.inf):
    """min over every b in (0, bmax] of max |M/M_b - 1|, exact to 1e-9 of the value: (value, b); (inf, nan) when no b gives a value below 1,
    (unknown, nan) when no fit can be made"""
    M, r, s = col.M, col.r, col.side
    if not (len(M) and np.isfinite(M).all() and np.isfinite(r).all() and np.all(M > 0) and np.all(r > 0)):
        return unknown(), math.nan
    ends = pieces(mem.c, r, s)
    if mut("nolimit"):
        bmax = math.inf
    return least(lambda d: common_b(mem.c, r, s, ends, 2 * M / (r * (1 + d)), 2 * M / (r * (1 - d)), bmax), rtol=1e-9)


def m_269(mem, r, side, lam, L):
    rho = side * np.sqrt(np.maximum((r / lam) ** 2 - 1, 0))
    mu = 0.5 * mem.K * (1 - L / lam ** 2)
    return 0.5 * r * (1 - lam ** 2 * rho * (rho * (mem.A(rho) + 1 / lam ** 2 - 1) + 2 * mu) / (1 + rho * rho))


def fit_lam(cols, L, K):
    """beta of min r = sqrt(L + beta e^{K v}), v = sqrt2 x+, by minimax over the columns: (max relative error, beta); (inf, nan) when no beta
    gives a value below 1, (unknown, nan) when no fit can be made"""
    x = np.array([c.r_min for c in cols])
    e = np.exp(K * SQ2 * np.array([c.xp for c in cols]))
    if not (cols and np.isfinite(x).all() and np.isfinite(e).all() and math.isfinite(L)):
        return unknown(), math.nan

    def interval(d):
        a = np.max(((x / (1 + d)) ** 2 - L) / e)
        b = np.min(((x / (1 - d)) ** 2 - L) / e)
        return 0.5 * (a + b) if a <= b else None

    return least(interval)


def fit_joint(M, base, g, cols, K):
    """min over (L, beta) of the larger of max |M/(base + L g) - 1| and max |min r/sqrt(L + beta e^{K v}) - 1|, exact: at a value d the M allow an
    interval of L, and with beta eliminated each pair of columns allows a half line. (value, L)"""
    x = np.array([c.r_min for c in cols])
    e = np.exp(K * SQ2 * np.array([c.xp for c in cols]))
    if not (cols and len(M) and all(np.isfinite(v).all() for v in (x, e, M, base, g)) and np.all(M > 0)):
        return unknown(), math.nan
    de = e[:, None] - e[None, :]

    def fit(d):
        a, b = p_range(M, base, g, d)
        rhs = e[:, None] * ((x / (1 - d)) ** 2)[None, :] - ((x / (1 + d)) ** 2)[:, None] * e[None, :]      # L (e_i - e_j) <= rhs_ij
        if np.any(rhs[de == 0] < 0):
            return None
        a = max(a, np.max(rhs[de < 0] / de[de < 0], initial=-np.inf))
        b = min(b, np.min(rhs[de > 0] / de[de > 0], initial=np.inf))
        return 0.5 * (a + b) if a <= b else None

    return least(fit)


def fit_K(cols, L):
    """K and beta both free, reported beside the rule: a scan of K over (1e-4, 3), then a bounded search between the best point's neighbors:
    (max relative error, K); (unknown, nan) when the scan finds no value below 1"""
    from scipy.optimize import minimize_scalar
    grid = np.geomspace(1e-4, 3.0, 300)
    vals = [fit_lam(cols, L, K)[0] for K in grid]
    j = int(np.argmin(vals))
    if not math.isfinite(vals[j]):
        return unknown(), math.nan
    res = minimize_scalar(lambda K: min(fit_lam(cols, L, K)[0], 2.0), bounds=(grid[max(j - 1, 0)], grid[min(j + 1, len(grid) - 1)]),
                          method="bounded", options=dict(xatol=1e-10))
    return (float(res.fun), float(res.x)) if res.fun < vals[j] else (vals[j], float(grid[j]))


def fit_269(mem, slices, recorded):
    """L from M on the slices (one value), beta from min r on the recorded columns; per slice (dM, dphi, dmin r). low: the least the largest of
    them can be over every (L, beta)"""
    M = np.concatenate([c.M for c in slices])
    base = np.concatenate([m_269(mem, c.r, c.side, c.r_min, 0.0) for c in slices])
    g = np.concatenate([m_269(mem, c.r, c.side, c.r_min, 1.0) for c in slices]) - base
    recorded = [c for c in recorded if c.inner]
    dM_all, L = minimax(M, base, g)
    if not math.isfinite(L):
        L = 1.0
    dlam, beta = fit_lam(recorded, L, mem.K)
    per = []
    for c in slices:
        dM = rel(c.M, m_269(mem, c.r, c.side, c.r_min, L))
        dphi = float(np.max(np.abs(c.phi - c.side * SQ2 * np.arccos(np.minimum(c.r_min / c.r, 1.0)))))
        if not math.isfinite(dphi):
            dphi = unknown()
        lam2 = L + beta * math.exp(mem.K * SQ2 * c.xp) if math.isfinite(beta) else math.nan
        dr = math.nan if math.isnan(lam2) else abs(c.r_min / math.sqrt(lam2) - 1) if lam2 > 0 else math.inf
        per.append((dM, dphi, dr))
    low = largest([fit_joint(M, base, g, recorded, mem.K)[0]] + [p[1] for p in per])
    return dict(L=L, beta=beta, dM_all=dM_all, dlam=dlam, per=per, low=low, n=len(recorded))


def candidates(mem, slices, recorded):
    """per slice: {candidate: (max relative difference, its free constant, the least that difference can be over its constants)}"""
    f269 = fit_269(mem, slices, recorded)
    out = []
    for n, c in enumerate(slices):
        d = {}
        d["Schwarzschild"] = minimax(c.M, np.zeros_like(c.M), np.ones_like(c.M))
        d["Schwarzschild-de Sitter"] = minimax(c.M, -mem.c * c.r ** 3, np.ones_like(c.M))
        d["family b"] = fit_b(mem, c)
        parts269 = [f269["dlam"]] + [v for p in f269["per"] for v in p[:2]]
        if not math.isfinite(f269["dM_all"]):      # no L was fitted
            parts269.append(f269["dM_all"])
        d = {k: (v, p, v) for k, (v, p) in d.items()}      # these fits are exact minima
        d["#269"] = (largest(parts269), f269["L"], f269["low"])
        out.append(d)
    return out, f269


def ref_equal_r(a, b):
    """b's M at column a's cells, at the same r on the same side of the minimum, interpolated in (ln r, ln M); nan where not compared.
    None when an M is not positive."""
    from scipy.interpolate import PchipInterpolator
    ref = np.full(len(a.r), np.nan)
    for s in (1.0, -1.0):
        at = np.flatnonzero(a.side == s)
        ra, rb, Mb = a.r[at], b.r[b.side == s], b.M[b.side == s]
        if len(ra) < 4 or len(rb) < 4:
            continue
        if not (np.all(a.M[at] > 0) and np.all(Mb > 0)):
            return None
        u, k = np.unique(np.log(rb), return_index=True)
        sel = (np.log(ra) >= u[0]) & (np.log(ra) <= u[-1])
        ref[at[sel]] = np.exp(PchipInterpolator(u, np.log(Mb[k]))(np.log(ra[sel])))
    return ref


def differs(a, ref, keep=None):
    """max |M_a/ref - 1| over the cells with a reference, those in keep only if given; unknown without a reference array, nan without a cell"""
    if ref is None:
        return unknown()
    sel = np.isfinite(ref) if keep is None else np.isfinite(ref) & keep
    return rel(a.M[sel], ref[sel])


def at_equal_r(a, b):
    """max |M_a/M_b - 1| at the same r on the same side of the minimum"""
    return differs(a, ref_equal_r(a, b))


def static_test(cols):
    """pairs of slices: the largest relative difference of min r and of M at equal r"""
    pairs = [(a, b) for i, a in enumerate(cols) for b in cols[i + 1:]]
    dM = [v for v in (at_equal_r(a, b) for a, b in pairs) if not math.isnan(v)]
    return max(abs(a.r_min / b.r_min - 1) for a, b in pairs), max(dM) if dM else math.nan


def by_u(col, s, off):
    """u = ln(r - off) increasing, M and the cell numbers on side s of the column's minimum"""
    sel = (col.side == s) & (col.r > off)
    u, k = np.unique(np.log(col.r[sel] - off), return_index=True)
    return u, col.M[sel][k], np.flatnonzero(sel)[k]


def ref_on_ray(a, p, q, t):
    """M of the ray a fraction t of the way from column p to column q at column a's cells, ln M at equal r - min r, linear in x+; nan where not compared.
    None when an M is not positive."""
    from scipy.interpolate import PchipInterpolator

    ref = np.full(len(a.r), np.nan)
    for s in (1.0, -1.0):
        (u, M, at), (up, Mp, _), (uq, Mq, _) = (by_u(c, s, c.r_min) for c in (a, p, q))
        if min(len(u), len(up), len(uq)) < 4:
            continue
        if not (np.all(M > 0) and np.all(Mp > 0) and np.all(Mq > 0)):
            return None
        inside = (u >= max(up[0], uq[0])) & (u <= min(up[-1], uq[-1]))
        if not inside.any():
            continue
        u, at = u[inside], at[inside]
        ref[at] = np.exp((1 - t) * PchipInterpolator(up, np.log(Mp))(u) + t * PchipInterpolator(uq, np.log(Mq))(u))
    return ref


def on_ray(a, p, q, t):
    """max |M_a/M - 1| against that ray over every cell all three columns have, and the same over r - min r > 1e-4 min r only, which is shown and not used"""
    ref = ref_on_ray(a, p, q, t)
    if ref is None:
        return unknown(), unknown()
    worst = [math.nan, math.nan]
    for n, sel in enumerate((np.isfinite(ref), np.isfinite(ref) & (a.r - a.r_min > 1e-4 * a.r_min))):
        if sel.any():
            worst[n] = rel(a.M[sel], ref[sel])
    return tuple(worst)


def weights(xs, x):
    """the cubic through four columns at xs, evaluated at x"""
    return [np.prod([(x - xs[j]) / (xs[k] - xs[j]) for j in range(4) if j != k]) for k in range(4)]


def ref_cubic(a, quad, x, matched):
    """M of the ray at x+ = x at column a's cells, cubic in x+ through the four columns quad: ln M at equal r - min r on each when matched, at equal r
    when not. For the order check only, whose differences are far below the error of a straight line between two columns."""
    from scipy.interpolate import PchipInterpolator
    w = weights([c.xp for c in quad], x)
    ref = np.full(len(a.r), np.nan)
    for s in (1.0, -1.0):
        ua, _, at = by_u(a, s, a.r_min if matched else 0.0)
        cs = [by_u(c, s, c.r_min if matched else 0.0) for c in quad]
        if min(len(ua), *(len(u) for u, _, _ in cs)) < 4:
            continue
        if not all(np.all(M > 0) for _, M, _ in cs):
            return None
        inside = (ua >= max(u[0] for u, _, _ in cs)) & (ua <= min(u[-1] for u, _, _ in cs))
        if inside.any():
            ref[at[inside]] = np.exp(sum(wk * PchipInterpolator(u, np.log(M))(ua[inside]) for wk, (u, M, _) in zip(w, cs)))
    return ref


def cubic_ray(a, quad, lo, hi):
    """x+ in [lo, hi] where the cubic through the four columns' min r is a's"""
    from scipy.optimize import brentq
    xs, rs = [c.xp for c in quad], [c.r_min for c in quad]
    return brentq(lambda x: float(np.dot(weights(xs, x), rs)) - a.r_min, lo, hi, xtol=1e-12)


def order_cells(a, mid, coarse, scale=(1.0, 1.0, 1.0)):
    """(M_coarse - M_mid)/(M_mid - M_a) at every cell of column a, the finest run; mid and coarse are the match records of the other two runs.
    nan where a cell is not compared. scale multiplies (coarse, mid, a), for the mutation."""
    refs = []
    for m in (coarse, mid):
        ref = m["ref4"]
        refs.append(np.full(len(a.r), np.nan) if ref is None else ref)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (refs[0] * scale[0] - refs[1] * scale[1]) / (refs[1] * scale[1] - a.M * scale[2])


def in_band(q):
    return np.isfinite(q) & (q >= ORDER[0]) & (q <= ORDER[1])


def order_of(a, mid, coarse, scale=(1.0, 1.0, 1.0)):
    """Design 8.6 on the finest run's column a: (cells with a partner in both other runs, those of them in band,
    whether at least 90 % are and the median ratio is, that median, the ratios)"""
    q = order_cells(a, mid, coarse, scale)
    refs = [m["ref4"] for m in (coarse, mid)]
    part = np.zeros(len(a.r), bool) if any(r is None for r in refs) else np.isfinite(refs[0]) & np.isfinite(refs[1])
    good = part & in_band(q)
    med = float(np.nanmedian(q[part])) if part.any() else math.nan
    met = bool(part.any() and good.sum() >= 0.9 * part.sum() and ORDER[0] <= med <= ORDER[1])
    return part, good, met, med, q


def match(slices, rec, xmax):
    """Design 8.3 and 8.4: each column of run a in slices against run b on the ray with the same smallest r, or at the same x+ when a's or b's column
    has no minimum of r; rec(xs) records b's columns at the x+ in xs.
    Per column: x (that ray's x+, None without one), how, dM, dM_far, at the same x+ the difference of M (same) and of min r (dr_same), ref, b's M at a's
    cells that dM is taken against, and ref4, the same by ref_cubic for the order check (each None without it). A column labelled X has its cells at
    x+ = X - h/2."""
    near4 = (-0.02, 0.0, 0.02, 0.04)
    wants = sorted({round(a.want + d, 6) for a in slices for d in (-0.5, 0.5) + near4 if a.want + d <= xmax})
    first = dict(zip(wants, columns(rec(tuple(wants)), wants)))
    found, near = [], []

    def same_x(a):
        quad = [first.get(round(a.want + d, 6)) for d in near4]
        return ref_cubic(a, quad, a.xp, False) if all(c is not None for c in quad) else None

    for a in slices:
        at = first[a.want]
        m = dict(want=a.want, xa=a.xp, x=None, how="no bracket", dM=unknown(), dM_far=unknown(), same=at_equal_r(a, at), dr_same=a.r_min / at.r_min - 1,
                 ref=None, ref4=None)
        # the second column of b, for the first guess of the ray: below, or above where the one below has no minimum
        by = next((first[v] for v in (a.want - 0.5, a.want + 0.5) if v in first and first[v].inner), None)
        rs = (a.r_min, at.r_min) + ((by.r_min,) if by else ())
        xs = []
        if mut("match_x"):
            m.update(x=at.xp, how="same x+", dM=m["same"], dM_far=m["same"], ref=ref_equal_r(a, at))
        elif not (a.inner and at.inner):
            m.update(x=at.xp, how="same x+, no minimum", dM=m["same"], dM_far=m["same"], ref=ref_equal_r(a, at), ref4=same_x(a))
        elif by is None:
            m["how"] = "no second column"
        elif max(rs) / min(rs) - 1 <= TOL:
            m.update(x=at.xp, how="static", dM=m["same"], dM_far=m["same"], ref=ref_equal_r(a, at), ref4=same_x(a))
        elif at.r_min != by.r_min:
            g = at.xp + (a.r_min - at.r_min) * (at.xp - by.xp) / (at.r_min - by.r_min)
            if math.isfinite(g):
                xs = [v for v in (round(0.02 * (round(g / 0.02) + k), 2) for k in range(-10, 11)) if 0 < v <= xmax]
        found.append(m)
        near.append(xs)
    if any(near):
        second = rec(tuple(v for xs in near for v in xs))
        for a, m, xs in zip(slices, found, near):
            cs = columns(second, xs)
            for i, (p, q) in enumerate(zip(cs, cs[1:])):
                if p.inner and q.inner and p.r_min != q.r_min and (p.r_min - a.r_min) * (q.r_min - a.r_min) <= 0:
                    t = (a.r_min - p.r_min) / (q.r_min - p.r_min)
                    dM, far = on_ray(a, p, q, t)
                    m.update(x=(1 - t) * p.xp + t * q.xp, how="matched", dM=dM, dM_far=far, ref=ref_on_ray(a, p, q, t))
                    quad = cs[i - 1:i + 3] if i else []
                    if len(quad) == 4 and all(c.inner for c in quad):
                        m["ref4"] = ref_cubic(a, quad, cubic_ray(a, quad, p.xp, q.xp), True)
                    break
    return found


def match_text(m):
    ray = f"ray x+ {m['x']:.4f}, {m['x'] - m['xa']:+.4f} ({m['how']})" if m["x"] is not None else f"no ray ({m['how']})"
    return (f"x+ = {m['want']:g}: M at the same x+ {fmt(m['same'])}; {ray}: M {fmt(m['dM'])}, "
            f"{fmt(m['dM_far'])} off the minimum; min r at the same x+ {m['dr_same']:+.2e}")


def recorder(c, h, dA, deg=3, jump=0.0, h_delta=None, kernel_mut=None):
    """records any columns of one case"""
    out = case(c, h, dA, deg, jump, h_delta, kernel_mut)
    data = case_data(c, h, dA, deg, jump, h_delta=h_delta)
    par = params(data.mem, kernel_mut)
    return lambda xs: record(data, float(out["rho_t"]), xs, par)


def constraint_bands(out, wants):
    """median over the slice columns of |C--| / (|r--| + |f- r-| + r phi-^2 / 2) in each band of x-"""
    h = float(out["h"])
    by = {round(float(w), 4): n for n, w in enumerate(out["want"])}
    vals = [[] for _ in BANDS]
    for w in wants:
        r, f, p = out["nodes"][by[round(w, 4)]]
        rmm = (r[2:] - 2 * r[1:-1] + r[:-2]) / h ** 2
        fm, rm, pm = ((a[2:] - a[:-2]) / (2 * h) for a in (f, r, p))
        res = np.abs(rmm + fm * rm - 0.5 * r[1:-1] * pm ** 2) / (np.abs(rmm) + np.abs(fm * rm) + 0.5 * r[1:-1] * pm ** 2)
        xm = np.arange(1, len(r) - 1) * h
        for k, (a, b) in enumerate(BANDS):
            v = res[(xm >= a) & (xm < b)]
            vals[k].extend(v[np.isfinite(v)])
    return [float(np.median(v)) if v else math.nan for v in vals]


def roundoff(out):
    """max over the recorded cells of r e^f |r+| ulp(r)/h / |M|"""
    h = float(out["h"])
    r, f, _, rp, rm = (out["cols"][:, q] for q in range(5))
    ok = np.isfinite(r)
    r, f, rp, rm = r[ok], f[ok], rp[ok], rm[ok]
    M = 0.5 * r * (1 + 2 * np.exp(f) * rp * rm)
    return float(np.max(r * np.exp(f) * np.abs(rp) * np.spacing(r) / h / np.abs(M)))


# --------------------------------------------------------------------------------------------------------------------
# controls
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail=""):
    results.append((cid, bool(ok)))
    say(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""))


def check_S1():
    import sympy as sp
    psi, c, b, rho = sp.symbols("psi c b rho", real=True)
    K = -2 * c / sp.pi
    KV = K * sp.Rational(101, 100) if mut("Kpot") else K
    V = -c * (3 - 2 * sp.cos(psi) ** 2) - KV * (3 * sp.sin(psi) * sp.cos(psi) + psi * (3 - 2 * sp.cos(psi) ** 2))
    fac = sp.diff(V, psi) - 4 * c * sp.cos(psi) * (2 / sp.pi * (sp.cos(psi) + psi * sp.sin(psi)) - sp.sin(psi))
    A = 1 + c * (rho ** 2 + 1) + K * (rho + (rho ** 2 + 1) * sp.atan(rho))
    F = A + 1 / b ** 2 - 1
    r = b * sp.sqrt(1 + rho ** 2)
    ph = sp.sqrt(2) * sp.atan(rho)
    f = -sp.log(F)

    def dp(g):
        return F * sp.diff(g, rho) / sp.sqrt(2)

    def dm(g):
        return -F * sp.diff(g, rho) / sp.sqrt(2)

    Vv = V.subs(psi, ph / sp.sqrt(2))
    Vp = sp.diff(V, psi).subs(psi, ph / sp.sqrt(2)) / sp.sqrt(2)
    rp, rm, pp, pm = dp(r), dm(r), dp(ph), dm(ph)
    rpm = -(rp * rm + F / 2) / r + Vv * r * F / 2
    eqs = dict(r=dm(rp) - rpm, f=dm(dp(f)) - (2 * rpm / r - pp * pm - Vv * F), phi=dm(pp) - (-(rp * pm + rm * pp) / r + F * Vp / 2),
               Cpp=dp(rp) + dp(f) * rp - r * pp ** 2 / 2, Cmm=dm(rm) + dm(f) * rm - r * pm ** 2 / 2)
    worst_f = max(abs(fac.evalf(50, subs={c: cc, psi: x})) for cc in (sp.Rational(-3, 2), -1) for x in (sp.Rational(-7, 5), sp.Rational(1, 7), sp.Rational(9, 7)))
    worst = {k: 0.0 for k in eqs}
    for cc in (sp.Rational(-3, 2), -1, sp.Rational(-3, 10)):
        for bb in (1, sp.Rational(6, 5), sp.Rational(1, 2)):
            for x in (sp.Rational(-2, 3), sp.Rational(1, 7), sp.Rational(5, 3)):
                for k, e in eqs.items():
                    worst[k] = max(worst[k], float(abs(e.evalf(50, subs={c: cc, b: bb, rho: x}, chop=False))))
    check("S1", "dV/dpsi factors as stated, and the family with throat b solves the three evolution equations and both constraints (checked symbolically, "
          "evaluated at 50 digits)", float(worst_f) < 1e-30 and max(worst.values()) < 1e-30,
          f"factorization {float(worst_f):.1e}; " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))


def direct_m(c, r, s, b):
    """m_b through A(rho) at 50 digits"""
    import mpmath as mp
    with mp.workdps(50):
        c, r, b = mp.mpf(c), mp.mpf(r), mp.mpf(b)
        rho = s * mp.sqrt((r / b) ** 2 - 1)
        A = 1 + c * (rho ** 2 + 1) - 2 * c / mp.pi * (rho + (rho ** 2 + 1) * mp.atan(rho))
        return float(r / 2 * (1 - (A + 1 / b ** 2 - 1) * b * b * rho * rho / (1 + rho * rho)))


def planted_b(mem, b):
    """cells of the family with throat b on both sides, from b (1 + 1e-6) to 37 b"""
    r = np.tile(b * (1 + np.linspace(0.001, 6.0, 40) ** 2), 2)
    s = np.repeat([1.0, -1.0], 40)
    return types.SimpleNamespace(M=np.array([direct_m(mem.c, x, y, b) for x, y in zip(r, s)]), r=r, side=s)


def check_S2():
    import sympy as sp
    t, c, r, u = sp.symbols("t c r u", positive=True)
    psi = sp.acos(t) + 2 * t * sp.sqrt(1 - t ** 2)
    zeros = []
    for s in (1, -1):
        rho = s * sp.tan(u)
        A = 1 + c * (rho ** 2 + 1) - 2 * c / sp.pi * (rho + (rho ** 2 + 1) * s * u)                 # atan(rho) = s u
        b = r * sp.cos(u)
        direct = 1 - (A + 1 / b ** 2 - 1) * b ** 2 * rho ** 2 / (1 + rho ** 2)
        closed = sp.cos(u) ** 2 - c * r ** 2 * (1 - sp.cos(u) ** 2) * (1 - 2 * s / sp.pi * (u + sp.cos(u) * sp.sin(u)))
        F = t ** 2 - c * r ** 2 * (1 - t ** 2) * (1 - 2 * s / sp.pi * (sp.acos(t) + t * sp.sqrt(1 - t ** 2)))
        zeros += [(direct - closed, u), (sp.diff(F, t) - 2 * t * (1 + c * r ** 2 * (1 - 2 * s / sp.pi * psi)), t)]
    zeros.append((sp.diff(psi, t) - (1 - 4 * t ** 2) / sp.sqrt(1 - t ** 2), t))
    worst_s = max(float(abs(e.evalf(50, subs={c: sp.Rational(-3, 2), r: sp.Rational(7, 2), v: x})))
                  for e, v in zeros for x in (sp.Rational(1, 7), sp.Rational(2, 3), sp.Rational(9, 10)))

    worst_n = 0.0
    for cc in (-1.5, -1.0):
        for bb in (0.3, 1.0, 9.3):
            for ratio in (1.001, 1.5, 2.0, 49.0, 51.0, 1e3, 6e4):
                for s in (1.0, -1.0):
                    x = bb * ratio
                    worst_n = max(worst_n, abs(float(m_b(ep.Member(cc), np.array([x]), np.array([s]), bb)[0]) / direct_m(cc, x, s, bb) - 1))

    mem, notes, ok = ep.Member(-1.5), [], True
    for b in (1.2, 7.0):
        d, got = fit_b(mem, planted_b(mem, b))
        ok &= d <= 1e-8 and abs(got / b - 1) <= 1e-6
        notes.append(f"planted b = {b:g}: d = {d:.1e} at b = {got:.6f}")
    col = planted_b(mem, 1.2)
    below = 1.2 * (1 - 1e-4)
    col.M, col.r, col.side = np.append(col.M, below / 2), np.append(col.r, below), np.append(col.side, 1.0)
    d, got = fit_b(mem, col)
    ok &= d <= 1e-8 and abs(got / 1.2 - 1) <= 1e-6
    notes.append(f"with a cell below the throat: d = {d:.1e} at b = {got:.6f}")
    d_lim, got = fit_b(mem, col, below)
    sample = min(rel(col.M, m_b(mem, col.r, col.side, x)) for x in np.geomspace(0.05, below, 4000))
    ok &= got <= below and d_lim > 10 * d and sample - 1e-2 <= d_lim <= sample + 1e-9 and abs(rel(col.M, m_b(mem, col.r, col.side, got)) / d_lim - 1) <= 1e-6
    notes.append(f"there with b <= min r: d = {d_lim:.3e} at b = {got:.6f}, the least sampled {sample:.3e}")
    col = planted_b(mem, 1.2)
    col.M = col.M * (1 + 0.02 * np.sin(7.0 * np.arange(len(col.M))))
    d, got = fit_b(mem, col)
    sample = min(rel(col.M, m_b(mem, col.r, col.side, x)) for x in np.geomspace(0.05, 2 * col.r.max(), 4000))
    ok &= sample - 1e-2 <= d <= sample + 1e-9 and abs(rel(col.M, m_b(mem, col.r, col.side, got)) / d - 1) <= 1e-6
    notes.append(f"cells off the family by 2 %: d = {d:.6e} at b = {got:.6f}, the least of 4000 sampled b {sample:.6e}")
    check("S2", "the family's M in t = b/r is the form through A(rho), with the derivative and the pieces the fit uses (checked symbolically, "
          "evaluated at 50 digits); the fit returns a planted b and is never above a sampled b", worst_s < 1e-40 and worst_n <= 1e-12 and ok,
          f"identities {worst_s:.1e}; float form against 50 digits {worst_n:.1e}; " + "; ".join(notes))


def check_K0():
    notes, same = [], True
    for c in MEMBERS:
        for h in (0.02, 0.01, 0.005):
            a = delta(c, h, 75.0, 2.0 * YEXT if mut("yext") else YEXT)
            b = delta(c, h)
            for name, x, y in zip(("dR", "dL"), a, b):
                n = min(x.shape[1], y.shape[1])
                diff = np.where((x[:, :n] != y[:, :n]).any(axis=0))[0]
                same &= len(diff) == 0
                if len(diff) or h == 0.005:
                    notes.append(f"c = {c:g}, h = {h:g}, {name}: {len(diff)} of {n} offsets differ"
                                 + (f", first {diff[0]}, max {np.abs(x[:, :n] - y[:, :n]).max():.1e}" if len(diff) else ""))
    check("K0", "the perturbation extracted with X = 145 equals the one with X = 75 on their common part, bit for bit (c = -1.5, -1; h = 0.02, 0.01, 0.005)",
          same, "; ".join(notes))


def check_K1():
    notes, same = [], True
    for c in MEMBERS:
        for h in (0.02, 0.01):
            data = case_data(c, h, 1e-4)
            mem = data.mem
            R0, L, k = data.rays(mem.rh - 1e-12 if mut("shift") else mem.rh)
            ref = rays217(mem, c, h, data.amp)
            n = int(round(25.0 / h)) + 1
            diff = [np.abs(R0[:, :n] - ref.Sp[:, :n]).max(axis=1), np.abs(L[:, :n] - ref.Sm[:, :n]).max(axis=1)]
            nd = int((R0[:, :n] != ref.Sp[:, :n]).sum() + (L[:, :n] != ref.Sm[:, :n]).sum())
            bad, rows, big = 0, 0, np.zeros(3)
            for (j, row, new, dead, dnew, icut), (j7, old7, new7, dold7, dnew7) in zip(sweep(R0[:, :n], L, h, params(mem)), ev.rows_iter(ref, ev.params(mem))):
                live = (dnew[:n] == 0) & (dnew7[:n] == 0)
                bad += int((new[:, live] != new7[:, :n][:, live]).sum() + (dnew[:n] != dnew7[:n]).sum())
                big = np.maximum(big, np.abs(new[:, live] - new7[:, :n][:, live]).max(axis=1))
                rows = j
            same &= nd == 0 and bad == 0 and rows == n - 1
            notes.append(f"c = {c:g}, h = {h:g}: data {nd} values differ (max r, f, phi {np.max(diff, axis=0)[0]:.1e}, {np.max(diff, axis=0)[1]:.1e}, "
                         f"{np.max(diff, axis=0)[2]:.1e}), rows to x- = {rows * h:g}: {bad} differ (max {big[0]:.1e}, {big[1]:.1e}, {big[2]:.1e}), k = {k!r}")
    check("K1", "with rho_t = rho_h the data and the evolution equal #217's mode_rays and rows_iter on x+, x- <= 25, bit for bit", same, "; ".join(notes))
    say("      what the fixed end changes against #217, over its own domain (the stored A*_h belongs to #217's data):")
    for c in MEMBERS:
        for h in (0.02, 0.01):
            mem = ep.Member(c)
            ours, own = delta(c, h), delta(c, h, own=True)
            n50 = int(round(X217 / h)) + 1              # the offsets #217's runs use
            dd = max(float(np.abs(x[:, :n50] - y[:, :n50]).max()) for x, y in zip(ours, own))
            size = max(float(np.abs(y[:, :n50]).max()) for y in own)
            with as217():
                ref = ev.member_rays(mem, RC, n50 - 1, h)
            sp = float(np.abs(ev.member_rays(mem, RC, int(round(XP / h)), h).Sp[:, :n50] - ref.Sp).max())
            sm = float(np.abs(ev.member_rays(mem, RC, int(round(XM / h)), h).Sm - ref.Sm[:, :int(round(XM / h)) + 1]).max())
            top = abs(a_star(c, h)) + max(DAS)
            say(f"      c = {c:g}, h = {h:g}: max |delta-hat| {size:.2g}, |delta-hat - #217's| {dd:.1e}; member rays {max(sp, sm):.1e}; data at |A| <= {top:.1e}: "
                f"at most {top * dd + max(sp, sm):.1e}")


def k2_worst(c, h, out_rho):
    """the rho* run against #217's gauge at x+, x-217 in {5, 10, 20}: relative differences of r, phi, M"""
    data = case_data(c, h, 1e-4, Xp=20.0 + 2 * h)
    mem = data.mem
    R0, L, k = data.rays(out_rho, mut("nolnk"))
    ref7 = rays217(mem, c, h, data.amp)
    E = (5.0, 10.0, 20.0)
    events = [(xp, xm) for xp in E for xm in E]

    def cell(row, new, i):
        a, b, cc, d = row[:, i - 1], row[:, i], new[:, i - 1], new[:, i]
        v = 0.25 * (a + b + cc + d)
        rp = (b[0] - a[0] + d[0] - cc[0]) / (2 * h)
        rm = (cc[0] - a[0] + d[0] - b[0]) / (2 * h)
        return np.array([v[0], v[2], 0.5 * v[0] * (1 + 2 * math.exp(v[1]) * rp * rm)])

    ref = {}
    for j, old, new, dold, dnew in ev.rows_iter(ref7, ev.params(mem)):
        for xp, xm in events:
            if j == int(round(xm / h)):
                ref[(xp, xm)] = cell(old, new, int(round(xp / h)) + 1)
    xfine = np.linspace(0.0, 30.0, 600001)
    zfine = ev.tortoise_rho(mem, RC, -xfine / SQ2)[0] - mem.rh
    where = {}
    for xp, xm in events:
        z7 = math.exp(float(np.interp(xm + 0.5 * h, xfine, np.log(zfine))))
        zo = (z7 - (out_rho - mem.rh)) / k
        X = float(np.interp(-math.log(zo), -np.log(zfine), xfine))
        where[(xp, xm)] = (X, int(math.floor(X / h - 0.5)))
    got = {key: {} for key in events}
    for j, row, new, dead, dnew, icut in sweep(R0, L, h, params(mem)):
        for key, (X, m0) in where.items():
            if m0 - 1 <= j - 1 <= m0 + 2:
                got[key][j - 1] = cell(row, new, int(round(key[0] / h)) + 1)
    worst = 0.0
    for key, (X, m0) in where.items():
        xs = (np.arange(m0 - 1, m0 + 3) + 0.5) * h
        V = np.array([got[key][m] for m in range(m0 - 1, m0 + 3)])
        mine = np.array([np.polyfit(xs - X, V[:, q], 3)[-1] for q in range(3)])
        worst = max(worst, float(np.max(np.abs(mine - ref[key]) / np.maximum(np.abs(ref[key]), [1.0, 1.0, 1e-30]))))
    return worst


def check_K2():
    notes, ok = [], True
    for c in MEMBERS:
        w = {h: k2_worst(c, h, float(case(c, h, 1e-4)["rho_t"])) for h in (0.02, 0.01)}
        ok &= w[0.01] <= 1e-4 and w[0.02] / w[0.01] >= 3.0
        notes.append(f"c = {c:g}: {w[0.02]:.2e} at h = 0.02, {w[0.01]:.2e} at h = 0.01, ratio {w[0.02] / w[0.01]:.2f}")
    check("K2", "the rho* run equals #217's gauge at the same events (r, phi, M; x+, x- in {5, 10, 20}) to 1e-4 at h = 0.01, falling by >= 3 from h = 0.02",
          ok, "; ".join(notes))


def check_K3():
    notes, ok = [], True
    for c in MEMBERS:
        a = columns(case(c, 0.01, 1e-4), SLICES)
        for m in match(a, recorder(c, 0.01, 1e-4, deg=2, jump=CONT_JUMP if mut("cont_jump") else 0.0), XP):
            ok &= abs(m["dr_same"]) <= TOL and m["dM"] <= TOL
            notes.append(f"c = {c:g}, {match_text(m)}")
    check("K3", "cubic and quadratic continuations below rho_h give the same min r at the same x+ and M(r) on the matched ray to 1e-3 "
          "(h = 0.01, A - A* = 1e-4)", ok, "; ".join(notes))


def stored_cases():
    out = []
    for c, h, dA in all_cases():
        p = os.path.join(RAW, "cols", case_name(c, h, dA) + ".npz")
        if os.path.exists(p):
            out.append((c, h, dA, dict(np.load(p))))
    return out


def check_R0():
    if mut("gauge217"):
        data = case_data(-1.5, 0.01, 1e-4, Xm=50.0)
        sets = [("c = -1.5, h = 0.01, rho_t = rho_h, x- <= 50", record(data, data.mem.rh, RECORD, params(data.mem)))]
    else:
        sets = [(case_name(c, h, dA), out) for c, h, dA, out in stored_cases()]
    vals = [(roundoff(out), name) for name, out in sets]
    worst = max(vals) if vals else (math.inf, "no stored case")
    check("R0", "the roundoff bound r e^f |r+| ulp(r)/h on M, over M, is <= 1e-4 at every recorded cell", worst[0] <= 1e-4,
          f"{len(vals)} runs, worst {worst[0]:.1e} in {worst[1]}")


def check_R1():
    notes, ok, n = [], True, 0
    for c in MEMBERS:
        for h in FINE[c]:
            case(c, h, 1e-4)
        for dA in DAS:
            paths = [os.path.join(RAW, "cols", case_name(c, h, dA) + ".npz") for h in FINE[c]]
            if not all(os.path.exists(p) for p in paths):
                continue
            med = []
            for h, p in zip(FINE[c], paths):
                out = dict(np.load(p))
                if mut("Vp_sign"):
                    data = case_data(c, h, dA)
                    out = record(data, float(out["rho_t"]), SLICES, params(data.mem, "Vp_sign"))
                med.append(constraint_bands(out, SLICES))
            ratios = [a / b for a, b in zip(*med) if math.isfinite(a) and math.isfinite(b)]
            ok &= bool(ratios) and min(ratios) >= 3.0
            n += 1
            notes.append(f"c = {c:g}, A - A* = {dA:g}: " + ", ".join(f"{a:.1e}/{b:.1e}" for a, b in zip(*med)))
    check("R1", "the constraint C--, which the kernel does not use, falls by >= 3 from one to the other of the two finest h on the slices in every x- band", ok and n > 0,
          f"{n} pairs; " + "; ".join(notes))


class Throat(ep.Member):
    """[BF06]'s family with throat b: r = b sqrt(1 + rho^2), A + 1/b^2 - 1 in place of A"""

    def __init__(self, c, b):
        self.b = float(b)
        super().__init__(c)

    def A(self, r):
        return super().A(r) + 1.0 / self.b ** 2 - 1.0

    def R(self, r):
        return self.b * np.sqrt(r * r + 1.0)


def planted_rec(mem, h, shift, amp=0.0, pert=None, kernel_mut=None, xmax=9.0):
    data = Data(mem, h, int(round(xmax / h)), int(round(XM / h)), amp, pert)
    par = params(mem, kernel_mut)
    return lambda xs: record(data, mem.rh + shift, xs, par)


def shift_of(c):
    return float(case(c, 0.01, 1e-4)["shift"])


def between_h(hs, coarse, rec_fine, xmax):
    """the planted columns of the coarser h against the finer run through the matching rule: (pass, note)"""
    ms = match(coarse, rec_fine, xmax)
    return all(m["dM"] <= TOL for m in ms), f"h = {hs[0]:g} against {hs[1]:g}: " + ", ".join(f"{m['how']} {fmt(m['dM'])}" for m in ms)


def check_P1():
    notes, ok = [], True
    for c in MEMBERS:
        mem, hs, rmax, (wants, pair_x) = ep.Member(c), FINE[c], RMAXC.get(c, math.inf), P1_COLS[c]
        recs = {h: planted_rec(mem, h, shift_of(c), a_star(c, h), delta(c, h), "pot101" if mut("pot101") else None) for h in hs}
        cols = {h: [col.upto(rmax) for col in columns(recs[h](wants), wants)] for h in hs}
        for h, cc in cols.items():
            fits = [fit_b(mem, col) for col in cc]
            dr, dM = static_test([col for col in cc if col.want in pair_x])
            ok &= all(d <= TOL and abs(b - 1) <= TOL for d, b in fits) and dr <= TOL and dM <= TOL
            notes.append(f"c = {c:g}, h = {h:g}, r <= {rmax:g}: "
                         + ", ".join(f"x+ = {col.want:g}: d = {d:.1e} at b = {b:.6f}" for col, (d, b) in zip(cc, fits))
                         + f"; static x+ = {pair_x[0]:g}, {pair_x[1]:g}: min r {dr:.1e}, M {dM:.1e}")
        good, note = between_h(hs, cols[hs[0]], recs[hs[1]], 9.0)
        ok &= good
        notes.append(note)
    check("P1", "the planted static member (A = A*_h) comes back: family b matches its columns to 1e-3 with b = 1 to 1e-3, the static pair reads as "
          "static, and the two finest h agree in M(r) to 1e-3", ok, "; ".join(notes))


def check_P2():
    notes, ok, wants = [], True, (6.0, 8.0)
    mem, ref = Throat(-1.5, 1.2), ep.Member(-1.5)
    recs = {h: planted_rec(mem, h, shift_of(-1.5)) for h in (0.01, 0.005)}
    cols = {h: columns(recs[h](wants), wants) for h in recs}
    for h, cc in cols.items():
        for col in cc:
            d, b = fit_b(ref, col)
            if mut("b1"):
                d, b = rel(col.M, m_b(ref, col.r, col.side, 1.0)), 1.0
            d1 = rel(col.M, m_b(ref, col.r, col.side, 1.0))
            ok &= d <= TOL and abs(b - 1.2) <= TOL and d1 > TOL
            notes.append(f"h = {h:g}, x+ = {col.want:g}: d = {d:.1e} at b = {b:.6f}, d(b = 1) = {d1:.1e}")
    good, note = between_h((0.01, 0.005), cols[0.01], recs[0.005], 9.0)
    ok &= good
    notes.append(note)
    check("P2", "the planted member with b = 1.2 (c' = 1.44 c, c = -1.5) comes back with b = 1.2 to 1e-3, b = 1 does not match, "
          "and the two resolutions agree in M(r) to 1e-3", ok, "; ".join(notes))


def planted_269(h, beta, v_shift=0.0, xmax=3.0, Xm=16.0):
    """records columns of #269's exact data, its corner at v = V0 + v_shift"""
    fam = pf.Family(-1.5, beta)
    Np, Nl = int(round(xmax / h)) + 1, int(round(Xm / h))
    Sp, Sm, _ = pf.ray_data(fam, pf.RHO_C, pf.V0 + v_shift, Np, h, Nl)

    class Planted:
        mem = ep.Member(-1.5)

        def __init__(self):
            self.h, self.Np, self.Nm = h, Np, Nl

        def rays(self, rho_t, nolnk=False):
            return np.ascontiguousarray(Sp.copy()), Sm, 1.0

    p = Planted()
    par = params(p.mem)
    return lambda xs: record(p, p.mem.rh, xs, par)


def check_P3():
    notes, ok, wants = [], True, (2.5, 3.0)
    mem, truth = ep.Member(-1.5), pf.Family(-1.5, 0.05)
    recs = {h: planted_269(h, 0.0 if mut("beta0") else 0.05) for h in (0.01, 0.005)}
    both = {h: columns(recs[h](wants), wants) for h in recs}
    for h, cols in both.items():
        lam = [abs(c.r_min / math.sqrt(truth.lam2(pf.V0 + SQ2 * c.xp)) - 1) for c in cols]
        fit = fit_269(mem, cols, cols)
        free = fit_K(cols, fit["L"])[1]
        dr, dM = static_test(cols)
        ok &= max(lam) <= TOL and largest(v for p in fit["per"] for v in p) <= TOL and fit["dlam"] <= TOL and (dr > TOL or dM > TOL)
        ok &= fit["low"] <= largest([fit["dlam"]] + [v for p in fit["per"] for v in p[:2]]) + 1e-12
        notes.append(f"h = {h:g}: min r against lambda {max(lam):.1e}; L = {fit['L']:.6f}, beta = {fit['beta']:.6f}; "
                     + ", ".join(f"(M {a:.1e}, phi {b:.1e}, min r {c:.1e})" for a, b, c in fit["per"]) + f"; static min r {dr:.1e}, M {dM:.1e}; K free {free:.5f} against {mem.K:.5f}; joint bound {fit['low']:.1e}")
    good, note = between_h((0.01, 0.005), both[0.01], recs[0.005], 3.0)
    ok &= good
    notes.append(note)
    check("P3", "the planted exact family (#269, beta = 0.05): min r = lambda(sqrt2 x+) to 1e-3, the #269 rule accepts it, the columns read as not static, "
          "and the two resolutions agree in M(r) to 1e-3", ok, "; ".join(notes))


def check_P4():
    notes, ok, wants, dv = [], True, (2.5, 3.0), 0.3
    a = columns(planted_269(0.01, 0.05)(wants), wants)
    for col, m in zip(a, match(a, planted_269(0.01, 0.05, v_shift=dv), 3.0)):
        off = m["x"] - (col.xp - dv / SQ2) if m["x"] is not None else math.inf
        ok &= abs(off) <= TOL and m["dM"] <= TOL and m["same"] > TOL
        notes.append(f"{match_text(m)}; x+ off the true ray by {off:+.1e}")
    check("P4", "the matching rule on #269's data from two corners (v = V0 and V0 + 0.3): the ray with b's x+ = a's - 0.3/sqrt2 is found to 1e-3, "
          "M agrees there to 1e-3 and differs at the same x+", ok, "; ".join(notes))


def check_P5():
    notes, ok, wants = [], True, (2.5, 2.75)
    hs = (0.01, 0.005, 0.0025)
    recs = [planted_269(h, 0.05) for h in hs]
    a = columns(recs[2](wants), wants)
    coarse, mid = (match(a, recs[n], 3.0) for n in (0, 1))
    scale = tuple(1 + h / 5 for h in hs) if mut("order1") else (1.0, 1.0, 1.0)
    for col, m1, m2 in zip(a, coarse, mid):
        part, good, met, med, _ = order_of(col, m2, m1, scale)
        ok &= met
        notes.append(f"x+ = {col.want:g}: {m1['how']}, {m2['how']}; {count_text(col, part, good, med, m2['ref'])}")
    check("P5", "the order check on #269's exact data at h = 0.01, 0.005, 0.0025: >= 90 % of the finest run's cells that have a partner have their ratio "
          "of differences in [3.364, 4.757], and the median is in it", ok, "; ".join(notes))


def first_bad(mem, col):
    """the smallest r of a cell of the column further than TOL from the member, and the largest |M/M_member - 1|"""
    d = np.abs(col.M / m_b(mem, col.r, col.side, 1.0) - 1)
    bad = ~(d <= TOL)
    return (float(col.r[bad].min()) if bad.any() else math.inf), float(np.max(d))


def planted_scan():
    say("planted static member (A = A*_h, rho* of the h = 0.01 case): each column's min r - 1, how far r rises behind it, "
        "max |M/M_member - 1| and the smallest r of a cell beyond 1e-3")
    for c, xs in ((-1.5, np.arange(6.0, 10.51, 0.25)), (-1.0, np.arange(5.0, 9.01, 0.5))):
        mem, xs = ep.Member(c), tuple(float(x) for x in xs)
        for h in FINE[c]:
            rec = planted_rec(mem, h, shift_of(c), a_star(c, h), delta(c, h), xmax=xs[-1])
            for col in columns(rec(xs), xs):
                r_bad, d = first_bad(mem, col)
                reach = col.r[col.side < 0]
                say(f"   c = {c:g}, h = {h:g}, x+ = {col.want:g}: "
                    + (f"min r - 1 = {col.r_min - 1:+.1e}, r behind it to {reach.max():.4g}" if col.inner else f"no minimum, r ends at {col.r[-1]:.6g}")
                    + f"; max d {fmt(d)}; first r beyond 1e-3: {r_bad:.4g}")


def controls(only=None):
    for cid, fn in CHECKS.items():
        if only and cid not in only:
            continue
        t0 = time.time()
        try:
            fn()
        except Exception as e:          # a check that cannot finish has failed
            import traceback
            traceback.print_exc()
            check(cid, "did not finish", False, repr(e))
        say(f"      {cid}: {time.time() - t0:.0f} s")


# --------------------------------------------------------------------------------------------------------------------
# verdicts and tables
# --------------------------------------------------------------------------------------------------------------------
def fmt(d):
    return "-" if math.isnan(d) else ">=1" if math.isinf(d) else f"{d:.2e}"


def event217(c, out, col, t):
    """the cell of the column at #217's diagonal event t: x+ = x-217 = t/sqrt2"""
    mem = ep.Member(c)
    z7 = ev.tortoise_rho(mem, RC, np.array([-t / 2.0]))[0][0] - mem.rh
    zo = (z7 - float(out["shift"])) / float(out["k"])
    x = np.linspace(0.0, XM, 250001)
    z = ev.tortoise_rho(mem, RC, -x / SQ2)[0] - mem.rh
    X = float(np.interp(-math.log(zo), -np.log(z), x))
    return X, float(np.interp(X, col.xm, col.r)), float(np.interp(X, col.xm, col.M))


def describe(c, out):
    mem = ep.Member(c)
    cc = columns(out, [float(w) for w in out["want"]])
    say("  column x+        " + " ".join(f"{col.want:>9.4g}" for col in cc))
    say("  min r            " + " ".join(f"{col.r_min:9.4f}" for col in cc))
    say("  at x-            " + " ".join(f"{col.x_min:9.3f}" for col in cc))
    say("  largest r        " + " ".join(f"{col.r.max():9.4g}" for col in cc))
    say(f"  phi in [{out['phi'][0]:.5f}, {out['phi'][1]:.5f}]; the two ends of V are -+ pi/sqrt2 = -+{math.pi / SQ2:.5f}")
    for col in columns(out, SLICES):
        say(f"  slice x+ = {col.want:g} (t = {SQ2 * col.want:.0f} on the diagonal)")
        say("      x-          r           M      2M/r        r+          r-         phi    lambda         q      -V/3")
        for x in sorted({2.0, 5.0, 8.0, 9.0, 10.0, 12.0, 16.0, 20.0, float(col.xm[-1])}):
            if x > col.xm[-1]:
                continue
            k = min(int(np.searchsorted(col.xm, x)), len(col.xm) - 1)
            r, f, p, rp, rm, M = col.r[k], col.f[k], col.phi[k], col.rp[k], col.rm[k], col.M[k]
            V = ep.pot(float(p), mem.c, mem.K)[0]
            say(f"  {col.xm[k]:7.3f} {r:11.5g} {M:11.5g} {2 * M / r:9.4g} {rp:10.3e} {rm:11.3e} {p:+9.5f} {r * math.cos(p / SQ2):9.4g} "
                f"{-2 * math.exp(f) * rp * rm / r ** 2:9.4f} {-V / 3:9.4f}")


def parts(mem, col):
    """the largest x- to which the member holds to 1e-3 from the initial ray, and the smallest r beyond which de Sitter with fitted M0 does"""
    d = np.abs(col.M / m_b(mem, col.r, col.side, 1.0) - 1)
    bad = np.where(~(d <= TOL))[0]
    k = (bad[0] if len(bad) else len(d)) - 1
    member = f"member to x- = {col.xm[k]:.3f} (r = {col.r[k]:.4g})" if k >= 0 else "member nowhere"
    tail = np.where(col.side < 0)[0]
    lo, hi = 0, len(tail)
    while lo < hi:
        mid = (lo + hi) // 2
        s = tail[mid:]
        if minimax(col.M[s], -mem.c * col.r[s] ** 3, np.ones(len(s)))[0] <= TOL:
            hi = mid
        else:
            lo = mid + 1
    if lo >= len(tail) - 1:
        return member + "; de Sitter nowhere"
    s = tail[lo:]
    M0 = minimax(col.M[s], -mem.c * col.r[s] ** 3, np.ones(len(s)))[1]
    return member + f"; de Sitter (M0 = {M0:.4g}) beyond r = {col.r[s[0]]:.4g} (x- >= {col.xm[s[0]]:.3f}, to r = {col.r[s[-1]]:.4g})"


def spans(r, keep):
    """the r range of the cells in keep, and how many of them there are"""
    return f"{r[keep].min():.4g} - {r[keep].max():.4g} ({int(keep.sum())})" if keep.any() else "none"


def count_text(col, part, good, med, lin):
    """design 8.6's counts for a column: what the order check covers, what it leaves out, and M between the two finest h there
    (lin: the other run's M at col's cells)"""
    out, lone = part & ~good, ~part
    text = (f"{len(col.r)} cells, {int(part.sum())} with a partner (r {spans(col.r, part)}), {int(good.sum())} in band "
            f"({100 * good.sum() / max(part.sum(), 1):.1f} % of those), median ratio {med:.4f}")
    if out.any():
        text += (f"; out of band: {int(out.sum())}, within {100 * (col.r[out].max() / col.r_min - 1):.2g} % of min r, M between the two finest h "
                 f"there {fmt(differs(col, lin, out))}")
    if lone.any():
        text += f"; without a partner: r {spans(col.r, lone)}, M between the two finest h there {fmt(differs(col, lin, lone))}"
    return text


def with_M(col, keep, M):
    """column col's cells in keep, with M replaced"""
    out = col.only(keep)
    out.M = M[keep]
    return out


def tenth(h_diff, d):
    """whether the h difference is at most a tenth of d, d taken as 1 where it is only known to be at least 1; never without an h difference"""
    if mut("noguard"):
        return h_diff <= d / 10
    return math.isfinite(h_diff) and h_diff <= min(d, 1.0) / 10


def row_verdict(met, left, other, hd):
    """(best candidate, its d, verdict) of one row. left and other: {candidate: (d, constant, lower bound of d over its constants)} of the finest
    run and of h_c; hd: the h difference of M; met: whether the row's cells pass the order check. A match rests on d, a non-match on the bounds."""
    if not left:
        return "-", math.nan, "undecided"
    best = min(left, key=lambda k: left[k][0])
    value = math.nan if any(math.isnan(v[0]) for v in left.values()) else left[best][0]      # no non-match while a candidate has no d
    matched = [k for k in left if other[k][0] <= TOL and left[k][0] <= TOL]
    if met and matched and hd <= TOL:
        best = min(matched, key=lambda k: left[k][0])
        return best, left[best][0], "match"
    bound = {k: v[0 if mut("seqbound") else 2] for k, v in left.items()}
    low = math.nan if any(math.isnan(v) for v in bound.values()) else min(bound.values())
    if met and not math.isnan(value) and low > TOL and tenth(hd, low):
        return best, value, "shown not to match"
    return best, value, "undecided"


def b_note(mem, col, left, best, verdict):
    """what a row says of family b's throat where that candidate decides it (its d is the row's, or its bound the least); the second d is
    printed only"""
    if not left or not (best == "family b" or all(left["family b"][2] <= v[2] for v in left.values())):
        return ""
    b = left["family b"][1]
    if not math.isfinite(b):
        return "; family b: d could not be taken" if math.isnan(left["family b"][0]) else "; family b: no b gives d < 1"
    if not b > col.r_min:
        return f"; family b: b = {b:.7g}, not above min r {col.r_min:.7g}"
    text = f"; family b: b = {b:.7g}, above min r {col.r_min:.7g}, M = r/2 on {int((col.r < b).sum())} of {len(col.r)} cells used"
    if verdict.startswith("shown not"):
        text += f"; least d with b <= min r {fmt(fit_b(mem, col, col.r_min)[0])}"
    return text


def no_static(a0, rr, met, d, hds):
    """whether no static solution of V is shown: min r differs between the slices by a0 and between h by rr, or M differs between the slices by d
    with the h differences hds"""
    rm = max(hds) if hds and not any(math.isnan(v) for v in hds) else math.inf
    return (a0 > TOL and rr <= a0 / 10) or (met and d > TOL and tenth(rm, d))


def check_V1():
    inf, nan, ok_d, small, far = math.inf, math.nan, 5e-4, 1e-5, 0.5

    def row(hd, *ds):
        left = {f"candidate {n}": (d[0], 1.0, d[1]) if isinstance(d, tuple) else (d, 1.0, d) for n, d in enumerate(ds)}
        return row_verdict(True, left, left, hd)[2]

    def static(d, *hds):
        return "none" if no_static(0.0, 0.0, True, d, list(hds)) else "not shown"

    cases = [("d inf, h difference inf", row(inf, inf), "undecided"), ("d nan", row(small, nan), "undecided"),
             ("h difference nan", row(nan, far), "undecided"), ("h difference inf", row(inf, far), "undecided"),
             ("d within TOL, h difference inf", row(inf, ok_d), "undecided"), ("d within TOL, h difference nan", row(nan, ok_d), "undecided"),
             ("one candidate's d nan, another's far", row(small, far, nan), "undecided"),
             ("static: d inf, h differences inf", static(inf, inf, inf), "not shown"), ("static: d nan", static(nan, small), "not shown"),
             ("static: one h difference nan", static(far, nan, small), "not shown"), ("static: h difference inf", static(far, inf), "not shown"),
             ("d far, h difference small", row(small, far), "shown not to match"), ("d inf, h difference small", row(small, inf), "shown not to match"),
             ("d within TOL, h difference small", row(small, ok_d), "match"), ("static: d far, h differences small", static(far, small, small), "none"),
             ("d far, lower bound within TOL", row(small, (far, ok_d)), "undecided"), ("d inf, lower bound far", row(small, (inf, far)), "shown not to match")]

    def ray(want, r, q):
        """a column with f = 0, r- = 1 and r+ = q, so M = r (1 + 2 q) / 2"""
        out = dict(cols=np.array([[r, 0 * r, 0 * r, q + 0 * r, 1 + 0 * r]]), want=[want], xp=[want], h=0.1)
        return Column(out, 0)

    def source(name, value, defined):
        """one way a difference can come out as not finite, read as d with a small h difference"""
        kind = "inf" if math.isinf(value) else "nan" if math.isnan(value) else f"{value:.2e}"
        cases.append((name, f"{kind}, {row(small, value)}", "inf, shown not to match" if defined else "nan, undecided"))

    pair, zero = np.array([1.0, 1.0]), np.array([0.0, 0.0])
    dip, rising = np.array([5.0, 4, 3, 2, 1, 2, 3, 4, 5]), np.arange(1.0, 10.0)
    good, bad = ray(1.0, dip, 0.1), ray(1.0, dip, -1.0)
    source("rel: candidate value 0", rel(pair, np.array([1.0, 0.0])), True)
    source("minimax: no parameter below 1", minimax(pair, zero, np.array([1.0, -1.0]))[0], True)
    mem = ep.Member(-1.0)
    source("fit_b: no b below 1", fit_b(mem, ray(1.0, dip, 1e40))[0], True)
    two = [ray(0.0, dip, 0.1), ray(100.0, dip, 0.1)]
    source("fit_joint: no L below 1", fit_joint(np.array([1.0, 1e15]), zero, pair, two, 0.5)[0], True)
    source("fit_lam: no beta below 1", fit_lam([ray(0.0, dip, 0.1), ray(100.0, dip, 0.1)], 0.0, 0.5)[0], True)
    source("rel: quotient overflows", rel(np.array([1e300]), np.array([1e-300])), False)
    source("rel: candidate value not finite", rel(pair, np.array([1.0, math.inf])), False)
    source("rel: 0/0", rel(zero, zero), False)
    source("minimax: M <= 0, no fit", minimax(np.array([-1.0, 1.0]), zero, pair)[0], False)
    source("minimax: base not finite", minimax(pair, np.array([math.nan, 0.0]), pair)[0], False)
    source("fit_lam: no column", fit_lam([], 0.0, 0.5)[0], False)
    source("fit_b: M <= 0, no fit", fit_b(mem, bad)[0], False)
    source("fit_joint: no column", fit_joint(pair, zero, pair, [], 0.5)[0], False)
    thin = [ray(0.0, dip, 0.1), ray(100.0, dip, 0.1)]
    thin[0].r_min = 1e-13
    source("fit_K: the scan finds no K", fit_K(thin, 1.0)[0], False)
    lost = ray(0.0, dip, 0.1)
    lost.r_min = math.nan
    source("fit_lam: min r not finite", fit_lam([lost], 0.0, 0.5)[0], False)
    source("differs: no reference, M <= 0", at_equal_r(bad, good), False)
    source("on_ray: no reference, M <= 0", on_ray(bad, good, good, 0.5)[0], False)
    source("match: no ray found", match([good], lambda xs: dict(
        cols=np.array([[dip if abs(x - 1.0) < 0.1 else rising, 0 * dip, 0 * dip, 0.1 + 0 * dip, 1 + 0 * dip] for x in xs]),
        want=list(xs), xp=list(xs), h=0.1), 2.0)[0]["dM"], False)
    broken = ray(1.0, dip, 0.1)
    broken.phi = np.where(np.arange(len(dip)) == 0, math.inf, 0.0)
    source("#269: phi not finite", candidates(mem, [broken], [good])[0][0]["#269"][0], False)
    source("#269: M <= 0, no L fitted", candidates(mem, [bad], [good])[0][0]["#269"][0], False)
    source("#269: no column with a minimum", candidates(mem, [good], [])[0][0]["#269"][0], False)
    dM = static_test([good, bad])[1]
    cases.append(("static: no reference, M <= 0", static(dM, small), "not shown"))
    for col in two:
        col.r_min = 2.0
    joint, seq = fit_joint(pair, zero, pair, two, 0.5)[0], fit_lam(two, 1.0, 0.5)[0]
    # min over L of max(1 - 1/L, 2/sqrt L - 1) = 2 sqrt 3 - 3, while the L fitted to M = 1 alone is 1
    cases.append(("#269: the joint bound with a known answer", f"{joint:.9f}", f"{2 * math.sqrt(3) - 3:.9f}"))
    cases.append(("#269: L then beta is above it", seq > 0.99, True))

    wrong = [f"{name}: {got}, not {want}" for name, got, want in cases if got != want]
    check("V1", "planted d and h differences through the verdict rules: a nan in either, or an inf h difference, shows neither a match "
          "nor a non-match, and a finite h difference shows both; d is inf only where a difference is known to be at least 1", not wrong,
          f"{len(cases)} cases; " + ("all as planted" if not wrong else "; ".join(wrong)))


CHECKS = dict(S1=check_S1, S2=check_S2, K0=check_K0, K1=check_K1, K2=check_K2, K3=check_K3, R0=check_R0, R1=check_R1, P1=check_P1, P2=check_P2, P3=check_P3, P4=check_P4,
              P5=check_P5, V1=check_V1)


def verdicts(c, dA, outs):
    """outs: {h: stored columns}. Returns table rows (c, dA, h, x+, t, best, d, r used, cells not used, verdict)."""
    mem, (hc, hf), ho = ep.Member(c), FINE[c], ORDER_H.get(c)
    ev_ = {}
    for h, out in outs.items():
        sl = columns(out, SLICES)
        rec = columns(out, [float(w) for w in out["want"]])
        cand, f269 = candidates(mem, sl, rec)
        ev_[h] = dict(slices=sl, cand=cand, f269=f269)
        rec = [col for col in rec if col.inner]
        say(f"  h = {h:g}: #269 fit L = {f269['L']:.6g} (M over the slices {fmt(f269['dM_all'])}), "
            + (f"beta = {f269['beta']:.6g} (min r over {len(rec)} columns {fmt(f269['dlam'])})" if math.isfinite(f269["beta"])
               else f"no beta at this L brings the min r error below 1 on {len(rec)} columns")
            + f"; over every L and beta the largest difference is at least {'1' if math.isinf(f269['low']) else fmt(f269['low'])}")
        for label, cs in (("slices", sl), ("all columns", rec)):
            err, K = fit_K(cs, f269["L"])
            say(f"    with K free on {label}: " + (f"K = {K:.5f} against -2c/pi = {mem.K:.5f}, min r {fmt(err)}"
                                                if math.isfinite(err) else "the scan found no K with a min r error below 1"))
        for col, d, (dM, dphi, dr) in zip(sl, cand, f269["per"]):
            say(f"    x+ = {col.want:g}: " + ", ".join(f"{k} {fmt(v[0])} ({v[1]:.6g})" for k, v in d.items())
                + f"; #269 parts M {fmt(dM)}, phi {fmt(dphi)}, min r {fmt(dr)}")
            say(f"      {parts(mem, col)}")
        dr, dM = static_test(sl)
        say(f"    between slices: min r {fmt(dr)}, M at equal r {fmt(dM)}")
    rows = []
    two = hc in ev_ and hf in ev_
    three = two and (ho is None or ho in ev_)
    ms = match(ev_[hc]["slices"], recorder(c, hf, dA), XP) if two else None
    h = hf if two else min(outs)
    fine = ev_[h]["slices"]
    used = [np.ones(len(col.r), bool) for col in fine]
    met, counted = [True] * len(fine), [""] * len(fine)
    good, m_all = fine, None
    if three:
        hd, how, at_hc = [m["dM"] for m in ms], [m["how"] for m in ms], dict(enumerate(ev_[hc]["cand"]))
    if three and ho is not None:
        coarse, mid = (match(fine, recorder(c, x, dA), XP) for x in (ho, hc))
        say(f"  order of the cells of h = {hf:g}: (M_{ho:g} - M_{hc:g}) / (M_{hc:g} - M_{hf:g}) in [{ORDER[0]:.3f}, {ORDER[1]:.3f}]")
        for n, (col, m1, m2) in enumerate(zip(fine, coarse, mid)):
            part, used[n], met[n], med, q = order_of(col, m2, m1)
            lin = np.full(len(col.r), np.nan) if m2["ref"] is None else m2["ref"]
            used[n] &= np.isfinite(lin)
            # design 8.6: M between the two finest h at the cells the order is taken on
            hd[n], how[n] = differs(col, lin, used[n]), m2["how"]
            counted[n] = count_text(col, part, used[n], med, lin)
            pc = ", ".join(f"{v:.2f}" for v in np.nanpercentile(q[part], (1, 10, 50, 90, 99))) if part.any() else "-"
            say(f"    x+ = {col.want:g}: {m1['how']}, {m2['how']}; ratio percentiles 1, 10, 50, 90, 99: {pc}; {counted[n]}")
        good = [col.only(k) for col, k in zip(fine, used)]
        have = [n for n, col in enumerate(good) if len(col.r)]
        recorded = columns(outs[hf], [float(w) for w in outs[hf]["want"]])
        m_all, at_hc = {}, {}
        if have:
            m_all = dict(zip(have, candidates(mem, [good[n] for n in have], recorded)[0]))
            other = [with_M(fine[n], used[n], mid[n]["ref"]) for n in have]
            at_hc = dict(zip(have, candidates(mem, other, recorded)[0]))
    for n, x in enumerate(SLICES):
        col, keep, d = fine[n], used[n], ev_[h]["cand"][n]
        left = d if m_all is None else m_all.get(n)              # the candidates refitted on the cells in band
        if not three:
            best = min(left, key=lambda k: left[k][0]) if left else "-"
            value = left[best][0] if left else math.nan
            verdict = f"needs h = {', '.join(f'{v:g}' for v in (ho, hc, hf) if v is not None)}"
        else:
            best, value, verdict = row_verdict(met[n], left, at_hc.get(n), hd[n])
            verdict += f" (h: {how[n]}, {fmt(hd[n])}"
            if ho is not None:
                verdict += f" on the cells used; self-convergence above r = {RMAXC[c]:g}; {'' if met[n] else 'order not met; '}{counted[n]}"
            verdict += ")"
        verdict += b_note(mem, good[n], left, best, verdict)
        rows.append((c, dA, h, x, SQ2 * x, best, value, spans(col.r, keep), spans(col.r, ~keep), verdict))
    if three:
        a = static_test(ev_[hf]["slices"])
        in_order = static_test(good) if all(len(col.r) for col in good) else (a[0], math.nan)
        rr = max(abs(x.r_min / y.r_min - 1) for x, y in zip(ev_[hc]["slices"], ev_[hf]["slices"]))
        none = no_static(a[0], rr, all(met), in_order[1], hd)
        static = a[0] <= TOL and in_order[1] <= TOL and all(met)
        say(f"  between h = {hc:g} and {hf:g}: min r at the same x+ {fmt(rr)}; M at equal r:")
        for m in ms:
            say(f"    {match_text(m)}")
        say(f"  static solutions of V: {'none' if none else ('not excluded' if static else 'undecided')} "
            f"(between slices at h = {hf:g}: min r {fmt(a[0])}, M {fmt(a[1])}"
            + (f", M on the cells in band {fmt(in_order[1])}" if ho is not None else "") + ")")
    return rows


def report():
    stored = stored_cases()
    table = []
    for c in MEMBERS:
        for dA in DAS:
            outs = {h: out for cc, h, d, out in stored if cc == c and d == dA}
            if not outs:
                continue
            say(f"\n== c = {c:g}, A - A* = {dA:g}")
            for h, out in sorted(outs.items(), reverse=True):
                say(f"  h = {h:g}: A = {float(out['amp'])!r}, rho_t - rho_h = {float(out['shift']):.12g}, k = {float(out['k']):.12g}, script {out['sha']}")
            h = min(outs)
            describe(c, outs[h])
            for t in (20.0, 30.0, 40.0):
                if dA != 1e-4:
                    break
                col = columns(outs[h], [round(t / SQ2, 6)])[0]
                X, r, M = event217(c, outs[h], col, t)
                say(f"  #217's diagonal at t = {t:g}: here x- = {X:.3f}, r = {r:.4f}, M = {M:.4f}")
            table += verdicts(c, dA, outs)
    say("\n   c    A - A*      h     x+     t  best candidate           max d     r used (cells)             cells not used             verdict")
    for c, dA, h, x, t, best, d, covered, excluded, v in table:
        say(f"{c:5g} {dA:9g} {h:6g} {x:6g} {t:5.0f}  {best:23s} {fmt(d):>8s}  {covered:26s} {excluded:26s} {v}")


# --------------------------------------------------------------------------------------------------------------------
# what delta-hat of another h changes
# --------------------------------------------------------------------------------------------------------------------
def relabeling(d, rho, A, sign, x):
    """A difference d = (dr, df, dphi) of two delta-hats on a ray against a relabeling of the static member there, which shifts rho by G:
    dr = R' G, dphi = phi' G, df = -dG/drho - c0. G comes from dr and dphi; df, integrated in rho, then tests it with two fitted constants."""
    R_rho, phi_rho = rho / np.sqrt(rho ** 2 + 1), SQ2 / (rho ** 2 + 1)
    G = (R_rho * d[0] + phi_rho * d[2]) / (R_rho ** 2 + phi_rho ** 2)
    w = d[1] * sign * A / SQ2
    total = G + np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(x))])
    basis = np.stack([np.ones_like(x), rho - rho[0]], axis=1)
    left = [np.abs(d[0] - R_rho * G).max(), np.abs(d[2] - phi_rho * G).max(), np.abs(total - basis @ np.linalg.lstsq(basis, total, rcond=None)[0]).max()]
    size = [np.abs(d[0]).max(), np.abs(d[2]).max(), np.abs(G).max()]
    return "left after the relabeling G: " + ", ".join(f"{n} {v:.2e} of {m:.2e}" for n, v, m in zip(("dr", "dphi", "G from df"), left, size))


def delta_parts():
    say("delta-hat extracted as #217 does at h, against h = 0.01, on the offsets 0 <= x <= 50 of each ray; Y = dr - (rho R/sqrt2) dphi does not see a relabeling")
    for c in MEMBERS:
        mem = ep.Member(c)
        d = {h: delta(c, h, own=True) for h in (0.02, 0.01, 0.005)}
        for h in (0.02, 0.005):
            for side, (ray, sign) in enumerate((("outgoing", 1.0), ("ingoing", -1.0))):
                step = max(h, 0.01)
                x = np.arange(int(round(50.0 / step)) + 1) * step
                rho, A, _ = ev.tortoise_rho(mem, RC, sign * x / SQ2)
                q = rho * mem.R(rho) / SQ2
                a, b = (d[k][side][:, np.round(x / k).astype(int)] for k in (h, 0.01))
                Ya, Yb = a[0] - q * a[2], b[0] - q * b[2]
                say(f"   c = {c:g}, h = {h:g}, {ray}: max |Y/Y_0.01 - 1| = {np.abs(Ya / Yb - 1).max():.1e}; max |dphi - dphi_0.01| = "
                    f"{np.abs(a[2] - b[2]).max():.3f} where max |dphi_0.01| = {np.abs(b[2]).max():.3f}")
                say("      difference: " + relabeling(a - b, rho, A, sign, x))
                say("      delta-hat_0.01 itself, which is no relabeling: " + relabeling(b, rho, A, sign, x))


def pair(title, a_case, b_case):
    """two cases (c, h, dA, h_delta[, kernel mutation]) on the slices through the matching rule"""
    say(title)
    a = columns(case(*a_case[:3], h_delta=a_case[3]), SLICES)
    for m in match(a, recorder(*b_case[:3], h_delta=b_case[3], kernel_mut=b_case[4] if len(b_case) > 4 else None), XP):
        say(f"   {match_text(m)}")


def diagonals():
    say("#217's own gauge and evolve_dep, c = -1.5, A - A* = 1e-4: r and M on the diagonal at t = 20, 30, 40; delta-hat extracted at h_delta")
    c, mem = -1.5, ep.Member(-1.5)
    for h in (0.02, 0.01, 0.005):
        for h_delta in (0.02, 0.01, 0.005):
            N = int(round(X217 / h))
            dR, dL = (np.array([np.interp(np.arange(N + 1) * h, np.arange(a.shape[1]) * h_delta, row) for row in a]) for a in delta(c, h_delta, own=True))
            with as217():
                d = ev.mode_rays(mem, RC, N, h, a_star(c, h) + 1e-4, dR, dL)
                rec = ev.evolve_dep(d, ev.params(mem), ev.Static(mem, RC, N, h), stop=False, record=True, tend=41.0)["rec"]
            at = [int(t * SQ2 / (2 * h)) for t in (20.0, 30.0, 40.0)]
            say(f"   grid h = {h:g}, h_delta = {h_delta:g}: r = " + ", ".join(f"{rec['r'][j]:.3f}" for j in at)
                + "; M = " + ", ".join(f"{rec['M'][j]:.4f}" for j in at))


def xinterp():
    """design 8.6: M on matched rays linear in x+ against cubic in x+, on P1's columns and on the stored c = -1 slices"""
    worst = [0.0]

    def show(title, a, ms):
        say(title)
        for col, m in zip(a, ms):
            if m["how"] != "matched":
                say(f"   x+ = {m['want']:g}: {m['how']}; no interpolation in x+, M {fmt(m['dM'])}")
                continue
            lin, cub = m["ref"], m["ref4"]
            if lin is None or cub is None:
                say(f"   x+ = {m['want']:g}: matched, {'linear' if lin is None else 'cubic'} reference missing")
                worst.append(math.inf)
                continue
            both = np.isfinite(lin) & np.isfinite(cub)
            diff = rel(lin[both], cub[both])
            worst.append(diff)
            say(f"   x+ = {m['want']:g}: matched, M linear {differs(col, lin):.3e} on {int(np.isfinite(lin).sum())} cells, cubic {differs(col, cub):.3e} on "
                f"{int(np.isfinite(cub).sum())}; on the {int(both.sum())} common cells the two references differ by at most {diff:.2e}, "
                f"and M linear {differs(col, lin, both):.3e}, cubic {differs(col, cub, both):.3e}")

    for c in MEMBERS:
        mem, hs, rmax, (wants, _) = ep.Member(c), FINE[c], RMAXC.get(c, math.inf), P1_COLS[c]
        recs = {h: planted_rec(mem, h, shift_of(c), a_star(c, h), delta(c, h)) for h in hs}
        a = [col.upto(rmax) for col in columns(recs[hs[0]](wants), wants)]
        show(f"P1, c = {c:g}, h = {hs[0]:g} against {hs[1]:g}, r <= {rmax:g}", a, match(a, recs[hs[1]], 9.0))
    a = columns(case(-1.0, 0.02, 1e-4), SLICES)
    show("stored slices, c = -1, A - A* = 1e-4: h = 0.02 (a) against h = 0.01 (b)", a, match(a, recorder(-1.0, 0.01, 1e-4), XP))
    say(f"the linear and cubic references differ by at most {largest(worst):.2e}: "
        + ("above 1e-4, so the h comparison takes the cubic" if not largest(worst) <= 1e-4 else "not above 1e-4, so the h comparison stays linear"))


def gauge():
    delta_parts()
    diagonals()
    kmut = ("pot101",) if mut("pot101") else ()
    for c in MEMBERS:
        pair(f"c = {c:g}, A - A* = 1e-4, grid h = 0.02: delta-hat of h = 0.02 (a) against delta-hat of h = 0.01 (b)",
             (c, 0.02, 1e-4, 0.02), (c, 0.02, 1e-4, 0.01) + kmut)
        pair(f"c = {c:g}, A - A* = 1e-4, delta-hat of h = 0.01: grid h = 0.02 (a) against grid h = 0.01 (b)",
             (c, 0.02, 1e-4, 0.01), (c, 0.01, 1e-4, 0.01) + kmut)


# --------------------------------------------------------------------------------------------------------------------
# post hoc, after R1 failed on the runs of record: the same march with one sum of the kernel taken in another order
# --------------------------------------------------------------------------------------------------------------------
def reordered_row_step():
    """ev.row_step with E + (W - S) in place of (E + W) - S"""
    source = inspect.getsource(ev.row_step.py_func)
    source = source[source.index("def row_step"):]
    line = "old[q, i + 1] + new[q, i] - old[q, i] + hh * g[q]"
    assert source.count(line) == 2
    space = dict(np=np, math=math, _F=ev._F)
    exec(source.replace(line, "old[q, i + 1] + (new[q, i] - old[q, i]) + hh * g[q]"), space)
    return nb.njit(space["row_step"])


def march(kernel, c, h, dA, rho_t, kernel_mut=None):
    """the slices of one case at a known rho*, with the given kernel; nothing is stored"""
    data = case_data(c, h, dA)
    prev, ev.row_step = ev.row_step, kernel
    try:
        return record(data, rho_t, SLICES, params(data.mem, kernel_mut))
    finally:
        ev.row_step = prev


def band_text(values, spec):
    return ", ".join("-" if v is None else format(v, spec) for v in values)


def post_hoc_b(coarse, fine, again):
    """option B, not R1: a band counts if the finer residual moved < 10 % when reordered; 2 bands at least, every ratio >= 3"""
    moved = [abs(b2 / b - 1) for b, b2 in zip(fine, again)]
    kept = [a / b if math.isfinite(a) and math.isfinite(b) and m < 0.1 else None for a, b, m in zip(coarse, fine, moved)]
    used = [r for r in kept if r is not None]
    return (f"residual moved by {band_text([None if math.isnan(m) else m for m in moved], '.0%')}; post hoc B, ratios where < 10 %: "
            f"{band_text(kept, '.2f')} ({'pass' if len(used) >= 2 and min(used) >= 3.0 else 'FAIL'})")


def reorder():
    """R1's six finest pairs, the finer run reordered; a difference of two summation orders estimates the rounding and does not bound it"""
    say("post hoc, gates nothing: R1's code, verdict and exit status are record's")
    kernel, original = reordered_row_step(), ev.row_step
    stored = {(c, h, dA): case(c, h, dA) for c in MEMBERS for h in FINE[c] for dA in DAS}
    c, h, dA = -1.0, FINE[-1.0][1], 1e-5
    again = march(original, c, h, dA, float(stored[c, h, dA]["rho_t"]))
    now, was = (columns(out, SLICES) for out in (again, stored[c, h, dA]))
    n = sum(int(np.sum(getattr(a, q) != getattr(b, q))) for a, b in zip(now, was) for q in ("r", "f", "phi", "rp", "rm"))
    say(f"original order again, c = {c:g}, h = {h:g}, A - A* = {dA:g}: {n} of {5 * sum(len(b.r) for b in was)} values differ from the stored run")
    below, total, worst_M, worst_r, worst_ulp = 0, 0, 0.0, 0.0, 0.0
    for c in MEMBERS:
        for dA in DAS:
            hc, hf = FINE[c]
            fine = stored[c, hf, dA]
            out = march(kernel, c, hf, dA, float(fine["rho_t"]))
            res = [constraint_bands(x, SLICES) for x in (stored[c, hc, dA], fine, out)]
            ratios = [a / b if math.isfinite(a) and math.isfinite(b) else None for a, b in zip(res[0], res[1])]
            below += sum(r is not None and r < 3.0 for r in ratios)
            total += sum(r is not None for r in ratios)
            say(f"c = {c:g}, A - A* = {dA:g}, h = {hf:g}: R1's ratios {band_text(ratios, '.2f')}; {post_hoc_b(*res)}")
            dM, dr, cells, compared = [], 0.0, 0, 0
            for a, b in zip(columns(fine, SLICES), columns(out, SLICES)):
                ref = ref_equal_r(a, b)
                ok = np.isfinite(ref)
                dM.extend(np.abs(a.M[ok] / ref[ok] - 1))
                dr = max(dr, abs(a.r_min / b.r_min - 1))
                cells, compared = cells + len(ref), compared + int(ok.sum())
            ulp = roundoff(fine)
            worst_M, worst_r, worst_ulp = max(worst_M, max(dM)), max(worst_r, dr), max(worst_ulp, ulp)
            say(f"   reordered against stored, three slices: M at equal r max {max(dM):.1e}, median {np.median(dM):.1e} ({compared} of {cells} "
                f"cells); min r {dr:.1e}; R0's one-ulp value for the stored run {ulp:.1e}")
    say(f"R1's ratios below 3: {below} of {total}")
    say(f"over the six finest runs: M at equal r differs by at most {worst_M:.1e}, min r by {worst_r:.1e}; R0's one-ulp value is at most {worst_ulp:.1e}")
    c, (hc, hf), dA = -1.5, FINE[-1.5], 1e-4
    res = [constraint_bands(march(k, c, h, dA, float(stored[c, h, dA]["rho_t"]), "Vp_sign"), SLICES)
           for k, h in ((original, hc), (original, hf), (kernel, hf))]
    say(f"mutation Vp_sign, c = {c:g}, A - A* = {dA:g}: {post_hoc_b(*res)}")


def main():
    global DEADLINE
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), None)
    if cmd is None or RAW is None:
        sys.exit(__doc__)
    if MUT is not None and MUT not in MUTATIONS:
        sys.exit(f"unknown mutation {MUT}; one of {', '.join(MUTATIONS)}")
    say(f"evolve_endstate.py {cmd} (script {SHA})" + (f", mutation {MUT}" if MUT else ""))
    t0 = time.time()
    if cmd == "controls":
        only = ARGS.get("only")
        controls(only.split(",") if only else ([MUTATIONS[MUT]] if MUT else None))
    elif cmd == "planted":
        planted_scan()
    elif cmd == "pilot":
        DEADLINE = time.time() + 4 * 3600
        case(-1.0, 0.0025, 1e-4)
    elif cmd == "runs":
        for c, h, dA in all_cases():
            case(c, h, dA)
    elif cmd == "case":
        case(float(ARGS["c"]), float(ARGS["h"]), float(ARGS["dA"]))
    elif cmd == "gauge":
        gauge()
    elif cmd == "xinterp":
        xinterp()
    elif cmd == "reorder":
        reorder()
    elif cmd == "record":
        controls()
        report()
    else:
        sys.exit(__doc__)
    bad = [c for c, ok in results if not ok]
    say(f"\n{cmd}: {len(results) - len(bad)} of {len(results)} checks pass" + (f", failed: {', '.join(bad)}" if bad else "") + f"; {time.time() - t0:.0f} s")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
