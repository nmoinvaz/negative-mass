#!/usr/bin/env python3
"""The null constraint of #39's double-null code read through the Misner-Sharp mass and its flux (#257). Design: constraint_flux.md.

The runs are #226's (constraint_plateau.py): its data, its two engines and its C_++ statistics, unchanged. The kernel they call
(dn.row_step, dn.cell_np) is wrapped to read the fields as they are made. Two residuals of the flux law are formed from them:
summed from the ray (A along x+, B along x-) and per cell (a, b).

    python3 constraint_flux.py symbolic [--mutate=sym_flux]                     K4: the identity between flux residual and constraint
    python3 constraint_flux.py controls --i226=DIR [--mutate=NAME]              K0-K4 on the coarsest h
    python3 constraint_flux.py run --job=NAME --i226=DIR --out=DIR [--mutate=NAME]
    python3 constraint_flux.py plant --raw=DIR                                  the plant runs alone
    python3 constraint_flux.py analyze --i226=DIR --raw=DIR [--mutate=NAME]     every table and verdict from the stored runs
    python3 constraint_flux.py causes --i226=DIR --raw=DIR                      where the failing verdicts come from
    python3 constraint_flux.py jobs --i226=DIR                                  the job names and their cost guess

DIR of --i226 is negative-mass-raw/I226-rpi5 (p*_h, bracket amplitudes, #226's records).
"""
import argparse
import glob
import json
import math
import os
import sys
import time
import types

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import constraint_plateau as cp     # noqa: E402
import dn                           # noqa: E402

SQ2 = math.sqrt(2.0)
TW = cp.TW
H, TC, XS, OFF = cp.CP["H"], cp.CP["Tc"], cp.CP["X"], cp.CP["off"]
PERT, BUMP_X, BUMP_W = cp.CP["raypert"], 5.0, 0.5
NAMES = ("A", "B", "a", "b")
LATTICE = 16                        # lattice spacing in units of the coarsest h of the D
BAND = cp.CP["band"]
R3_LIFT, R4_TOL = 1.4, 0.05
R5_SUMMED, R5_CELL = (3.0, 4.0), (4.0, 5.0)
CONTROL_TOL = 1e-12
SHARED = 38                         # job names per D that #226 also ran
RUN_MUTATIONS = ("flux_sign", "mass_exponent")
CONTROL_MUTATIONS = dict(hook_writes="K0", left_rule="K1", diag_shift="K2", rcut="K3", sym_flux="K4")
ANALYZE_MUTATIONS = RUN_MUTATIONS + ("q_exp", "no_pert", "scale_lift", "swap_forms")


# --------------------------------------------------------------------------------------------------------------------
# K4
# --------------------------------------------------------------------------------------------------------------------
def symbolic(mutate=None):
    """d_a M + (r^n/n) e^f r_b sum eps phi_a^2 = r^(n-1) e^f (r_b C_aa + r_a E) for any r, f, phi, with (a, b) = (+, -) and (-, +)."""
    import sympy as sp
    xp, xm, n, eps = sp.symbols("xp xm n eps")
    r, f, ph = [sp.Function(s)(xp, xm) for s in ("r", "f", "ph")]
    M = r ** (n - 1) * (1 + 2 * sp.exp(f) * r.diff(xp) * r.diff(xm)) / 2
    E = r.diff(xp, xm) + (n - 1) * (r.diff(xp) * r.diff(xm) + sp.exp(-f) / 2) / r
    sg = -1 if mutate == "sym_flux" else 1
    ok = True
    for a, b, name in ((xp, xm, "+"), (xm, xp, "-")):
        C = r.diff(a, 2) + f.diff(a) * r.diff(a) + (r / n) * eps * ph.diff(a) ** 2
        lhs = M.diff(a) + sg * (r ** n / n) * sp.exp(f) * r.diff(b) * eps * ph.diff(a) ** 2
        rhs = r ** (n - 1) * sp.exp(f) * (r.diff(b) * C + r.diff(a) * E)
        rest = sp.simplify(sp.expand(sp.powsimp(sp.expand(lhs - rhs), deep=True)))
        ok = check(f"K4{name}", "identity: flux residual = r^(n-1) e^f (r_b C_aa + r_a E)", rest == 0) and ok
    return ok


def check(cid, text, ok, detail=""):
    print(f"{'ok  ' if ok else 'FAIL'} {cid:5s} {text}{'  [' + detail + ']' if detail else ''}", flush=True)
    return bool(ok)


# --------------------------------------------------------------------------------------------------------------------
# the residuals
# --------------------------------------------------------------------------------------------------------------------
def ipow(r, k):
    """r^k; by products in binary128, where powl is slow."""
    if r.dtype != np.longdouble:
        return r ** k
    out = r
    for _ in range(k - 1):
        out = out * r
    return out


def flux(n, eps, r, f, r_other, g):
    """-(r^n/n) e^f r_other sum eps (d phi)^2, g the derivatives (field, node) along the direction of the flux."""
    sm = sum(eps[k] * g[2 + k] ** 2 for k in range(len(eps)))
    sgn = -1.0 if dn.mut("flux_sign") else 1.0
    return -sgn * (ipow(r, n) / n) * np.exp(f) * r_other * sm


class Acc:
    """Maxima over the nodes i + j <= smax (both ends for a cell), per time bin, on the shared lattice, and whole fields if keep."""

    def __init__(self, n, h, N, eps, smax, nb, stride=None, lat_t=None, keep=False, mutate=None):
        self.n, self.h, self.N, self.eps, self.smax, self.nb, self.mutate = n, h, N, eps, smax, nb, mutate
        self.best = {w: (0.0, 0, 0) for w in NAMES}
        self.bins = {w: np.zeros(nb) for w in NAMES}
        self.nonfinite = 0
        self.dead = 0
        self.stride, self.lat_t = stride, lat_t
        self.lat = {}
        if stride:
            self.nl = int(math.floor(lat_t / (stride * h) + 1e-9)) + 1
        self.full = {w: np.full((N + 1, N + 1), np.nan) for w in NAMES} if keep else None

    def lattice(self, name, i, j, v):
        if not self.stride:
            return
        s = self.stride
        m = (i % s == 0) & (j % s == 0) & ((i + j) * self.h <= self.lat_t * (1 + 1e-12))
        if not m.any():
            return
        if name not in self.lat:
            self.lat[name] = np.full((self.nl, self.nl), np.nan)
        self.lat[name][i[m] // s, j[m] // s] = np.asarray(v[m], np.float64)

    def take(self, name, i, j, v, far):
        """v at the nodes (i, j); far is i + j of the farthest node v is formed from."""
        m = far <= self.smax
        if not m.any():
            return
        i, j, v = i[m], j[m], v[m]
        x = np.abs(v).astype(np.float64)
        bad = ~np.isfinite(x)
        self.nonfinite += int(bad.sum())
        x[bad] = 0.0
        k = int(np.argmax(x))
        if x[k] > self.best[name][0]:
            self.best[name] = (float(x[k]), int(i[k]), int(j[k]))
        b = np.minimum(((i + j) * self.h / SQ2 / TW).astype(int), self.nb - 1)
        np.maximum.at(self.bins[name], b, x)
        self.lattice(name, i, j, v)
        if self.full is not None:
            self.full[name][i, j] = v.astype(np.float64)


class RowFlux:
    """Fed row j = 0, 1, 2, ...; row j is processed once row j + 1 is known (the last row of the grid at the end)."""

    def __init__(self, acc, planted=None):
        self.acc, self.planted = acc, planted
        self.rows = []
        self.last = -1

    def row(self, U, dead):
        a = self.acc
        self.last += 1
        a.dead += int(np.count_nonzero(dead[: max(0, min(a.N + 1, a.smax - self.last + 1))]))
        self.rows = (self.rows + [U.copy()])[-3:]
        if self.last == 2:
            self.process(0, 0)
        if self.last >= 2:
            self.process(self.last - 1, 1)

    def finish(self):
        if self.last == self.acc.N:
            self.process(self.last, 2)

    def process(self, j, col):
        a = self.acc
        h, n, N = a.h, a.n, a.N
        res = types.SimpleNamespace(G=np.stack(self.rows, axis=2), d=types.SimpleNamespace(h=h, n=n, eps=a.eps))
        M = dn.mass_nodes(res)[:, col]
        gp, gm = [g[:, :, col] for g in dn.node_derivs(res)]
        r, f = res.G[0, :, col], res.G[1, :, col]
        Pp = flux(n, a.eps, r, f, gm[0], gp)
        Pm = flux(n, a.eps, r, f, gp[0], gm)
        i = np.arange(N + 1)
        J = np.full(N + 1, j)

        def summed(P):
            step = h * P[:-1] if a.mutate == "left_rule" else 0.5 * h * (P[1:] + P[:-1])
            return np.concatenate([[0.0], np.cumsum(step)])

        a.take("A", i, J, (M - M[0]) - summed(Pp), i + j)
        a.take("a", i[:-1], J[:-1], (M[1:] - M[:-1]) / h - 0.5 * (Pp[:-1] + Pp[1:]), i[:-1] + 1 + j)
        if j == 0:
            self.M0, self.accM = M.copy(), np.zeros_like(M)
        else:
            self.accM = self.accM + (h * self.Pm if a.mutate == "left_rule" else 0.5 * h * (Pm + self.Pm))
            a.take("b", i, J - 1, (M - self.M) / h - 0.5 * (self.Pm + Pm), i + j)
        a.take("B", i, J, (M - self.M0) - self.accM, i + j)
        self.M, self.Pm = M, Pm
        if self.planted is not None:
            self.plant(j, i, J, f, gp[0], gm[0])

    def plant(self, j, i, J, f, rp, rm):
        a = self.acc
        h = a.h
        (Qp, Qm), (Qpn, Qmn) = self.planted
        ef = np.exp(f)
        for tag, qp, qm in (("", Qp, Qm), ("n", Qpn, Qmn)):
            Fp, Fm = ef * rm * qp, ef * rp * qm[j]
            PA = np.concatenate([[0.0], np.cumsum(0.5 * h * (Fp[1:] + Fp[:-1]))])
            if j == 0:
                setattr(self, "PB" + tag, np.zeros_like(Fm))
            else:
                setattr(self, "PB" + tag, getattr(self, "PB" + tag) + 0.5 * h * (Fm + getattr(self, "Fm" + tag)))
            setattr(self, "Fm" + tag, Fm)
            sel = i + J <= a.smax
            a.lattice("PA" + tag, i[sel], J[sel], PA[sel])
            a.lattice("PB" + tag, i[sel], J[sel], getattr(self, "PB" + tag)[sel])


class DiagFlux:
    """Fed the diagonals s = i + j = 0, 1, 2, ... as (field, i) arrays; diagonal s is processed once s + 2 is known."""

    def __init__(self, acc):
        self.acc = acc
        self.D = {}
        N = acc.N
        self.M = self.Pp = self.Pm = None
        self.M0p, self.accP = np.zeros(N + 1, np.longdouble), np.zeros(N + 1, np.longdouble)
        self.M0m, self.accM = np.zeros(N + 1, np.longdouble), np.zeros(N + 1, np.longdouble)
        self.dtype = None

    def push(self, s, U):
        if self.dtype is None:
            self.dtype = U.dtype
            for q in ("M0p", "accP", "M0m", "accM"):
                setattr(self, q, getattr(self, q).astype(U.dtype))
        self.D[s] = U
        if s - 2 >= 0 and s - 2 <= self.acc.smax:
            self.process(s - 2)
        self.D.pop(s - 4, None)

    def derivs(self, m, i, j):
        """d/dx+ and d/dx- at the nodes of diagonal m, with np.gradient's stencils."""
        N, h, D = self.acc.N, self.acc.h, self.D
        U = D[m]
        nf = U.shape[0]
        gp, gm = np.empty((nf, len(i)), U.dtype), np.empty((nf, len(i)), U.dtype)
        for g, along, di in ((gp, i, 1), (gm, j, 0)):
            mid = np.flatnonzero((along > 0) & (along < N))
            if len(mid):
                k = i[mid]
                g[:, mid] = (D[m + 1][:, k + di] - D[m - 1][:, k - di]) / (2.0 * h)
            for k in np.flatnonzero(along == 0):
                c = i[k]
                g[:, k] = (-1.5 / h) * U[:, c] + (2.0 / h) * D[m + 1][:, c + di] + (-0.5 / h) * D[m + 2][:, c + 2 * di]
            for k in np.flatnonzero(along == N):
                c = i[k]
                g[:, k] = (0.5 / h) * D[m - 2][:, c - 2 * di] + (-2.0 / h) * D[m - 1][:, c - di] + (1.5 / h) * U[:, c]
        return gp, gm

    def process(self, m):
        a = self.acc
        h, n, N = a.h, a.n, a.N
        i = np.arange(max(0, m - N), min(N, m) + 1)
        j = m - i
        gp, gm = self.derivs(m, i, j)
        r, f = self.D[m][0, i], self.D[m][1, i]
        ex = n if dn.mut("mass_exponent") else n - 1
        M = ipow(r, ex) * (1 + 2 * np.exp(f) * gp[0] * gm[0]) / 2
        Pp = flux(n, a.eps, r, f, gm[0], gp)
        Pm = flux(n, a.eps, r, f, gp[0], gm)
        x0, y0 = i == 0, j == 0
        xin, yin = i >= 1, j >= 1
        self.M0p[j[x0]], self.accP[j[x0]] = M[x0], 0
        self.M0m[i[y0]], self.accM[i[y0]] = M[y0], 0
        if xin.any():
            k = i[xin] - 1
            if a.mutate == "diag_shift":
                k = k + (j[xin] > 0)
            Pp0, M0 = self.Pp[k], self.M[i[xin] - 1]
            self.accP[j[xin]] += 0.5 * h * (Pp[xin] + Pp0)
            a.take("a", i[xin] - 1, j[xin], (M[xin] - M0) / h - 0.5 * (Pp0 + Pp[xin]), m + 0 * i[xin])
        if yin.any():
            k = i[yin]
            Pm0, M0 = self.Pm[k], self.M[k]
            self.accM[k] += 0.5 * h * (Pm[yin] + Pm0)
            a.take("b", k, j[yin] - 1, (M[yin] - M0) / h - 0.5 * (Pm0 + Pm[yin]), m + 0 * k)
        a.take("A", i, j, (M - self.M0p[j]) - self.accP[j], i + j)
        a.take("B", i, j, (M - self.M0m[i]) - self.accM[i], i + j)
        for name, v in (("M", M), ("Pp", Pp), ("Pm", Pm)):
            arr = np.full(N + 1, np.nan, v.dtype)
            arr[i] = v
            setattr(self, name, arr)


# --------------------------------------------------------------------------------------------------------------------
# the engines of #226 with the kernel wrapped
# --------------------------------------------------------------------------------------------------------------------
def run_row(d, acc, jmax, planted=None, rcut=None):
    fx = RowFlux(acc, planted)
    real = dn.row_step
    fx.row(d.Sp, np.zeros(d.N + 1, np.uint8))

    def hook(old, new, dold, dnew, *args):
        real(old, new, dold, dnew, *args)
        if acc.mutate == "hook_writes":
            new[0, 1:] *= 1.0 + 1e-12
        fx.row(new, dnew)

    dn.row_step = hook
    try:
        st, _ = cp.stream(d, jmax=jmax, rcut=rcut)
    finally:
        dn.row_step = real
    fx.finish()
    return st.tv


def run_diag(d, acc, Sc, dtype, noise=0.0, seed=1):
    fx = DiagFlux(acc)
    real = dn.cell_np
    N, nf = d.N, d.nf
    state = dict(s=1)

    def hook(S, E, W, h, par, eps):
        state["s"] += 1
        s = state["s"]
        lo, hi = max(1, s - N), min(N, s - 1)
        assert E.shape[1] == hi - lo + 1
        if s == 2:
            U0 = np.full((nf, N + 1), np.nan, S.dtype)
            U0[:, 0:1] = S
            fx.push(0, U0)
        U = np.full((nf, N + 1), np.nan, E.dtype)
        U[:, lo - 1:hi] = W
        U[:, lo:hi + 1] = E
        fx.push(s - 1, U)
        out = real(S, E, W, h, par, eps)
        if acc.mutate == "hook_writes":
            out = out * (1.0 + 1e-12)
        if s <= acc.smax:
            with np.errstate(all="ignore"):
                acc.dead += int(np.count_nonzero(~np.all(np.isfinite(out), axis=0) | (out[0] < cp.CRIT["rcut"])
                                                 | (np.exp(-out[1]) > cp.CRIT["fcut"])))
        return out

    dn.cell_np = hook
    try:
        r = cp.stream_diag(d, dtype, Sc=Sc + 1, noise=noise, seed=seed)
    finally:
        dn.cell_np = real
    return r["tv"]


# --------------------------------------------------------------------------------------------------------------------
# jobs
# --------------------------------------------------------------------------------------------------------------------
SETS = dict(st=("static", "row", "f8"), sm=("Sm", "row", "f8"), sp=("Sp", "row", "f8"), blo=("lo", "row", "f8"), bhi=("hi", "row", "f8"),
            stq=("static", "diag", "f16"), sqm=("Sm", "diag", "f16"), sqp=("Sp", "diag", "f16"), bqlo=("lo", "diag", "f16"))


def jobs():
    """name -> spec, names as #226's where it has the job."""
    J = {}
    for D in (5, 6):
        for k in range(4):
            for tag, (member, engine, dtype) in SETS.items():
                J[f"{tag}_D{D}_k{k}"] = dict(D=D, k=k, member=member, engine=engine, dtype=dtype,
                                             lattice=tag in ("sm", "sqm") and k >= 1)
        for k, amps in ((0, (1, 16, 256)), (2, (1, 16, 256)), (3, (256,))):
            for a in amps:
                J[f"sn{a}m_D{D}_k{k}"] = dict(D=D, k=k, member="Sm", engine="diag", dtype="f8", noise=a)
        for k in (2, 3):
            J[f"smutpert_D{D}_k{k}"] = dict(D=D, k=k, member="Sm", engine="row", dtype="f8", pert=PERT, lattice=True)
    return J


def amplitude(spec, i226):
    D, k, member = spec["D"], spec["k"], spec["member"]
    if member == "static":
        return 0.0
    T = json.load(open(os.path.join(i226, "pstar_table.json")))[str(D)]
    if member in ("Sm", "Sp"):
        return T["pstar"][k] + (-OFF if member == "Sm" else OFF)
    if k < 3:
        return T[member][k]
    ext, = glob.glob(os.path.join(i226, "pstar_ext", f"D{D}_h*.json"))
    return json.load(open(ext))[member]


def geometry(spec):
    """(n, h, family, Tc, X, N, Sc) of a job."""
    D, k, member = spec["D"], spec["k"], spec["member"]
    kind = "static" if member == "static" else ("S" if member in ("Sm", "Sp") else "B")
    Tc = TC[kind] if kind == "static" else TC[kind][D]
    X = XS[kind] if kind == "static" else XS[kind][D]
    h = H[D][k]
    return D - 2, h, "static" if kind == "static" else "S", Tc, X, int(round(X / h)), int(math.floor(Tc * SQ2 / h + 1e-9))


def data(n, h, N, family, A, dtype="f8", pert=0.0):
    pulses, sym, eps = cp.pulses_of(family, A)
    return cp.ellis_rays_x(n, N, h, pulses=pulses, symmetric=sym, eps=eps, dtype=np.longdouble if dtype == "f16" else np.float64,
                           ray_pert=pert)


def planted_q(clean, pert):
    """Q = r^(n-1) Delta C on the two rays for r -> r (1 + pert g), and the same with r^n (mutation q_exp)."""
    h, n, N = clean.h, clean.n, clean.N
    x = np.arange(N + 1) * h
    u = (x - BUMP_X) / BUMP_W
    g = np.exp(-u ** 2)
    g1 = -2 * u / BUMP_W * g
    g2 = (4 * u ** 2 - 2) / BUMP_W ** 2 * g
    out = []
    for ex in (n - 1, n):
        out.append(tuple(S[0] ** ex * pert * (S[0] * g2 + 2 * np.gradient(S[0], h, edge_order=2) * g1) for S in (clean.Sp, clean.Sm)))
    return out


def run_slab(spec, A, mutate=None, keep=False, rcut=None):
    """One run over the slab: the record and the accumulator."""
    t0 = time.time()
    n, h, family, Tc, X, N, Sc = geometry(spec)
    d = data(n, h, N, family, A, spec["dtype"], spec.get("pert", 0.0))
    k = spec["k"]
    h0 = H[spec["D"]][0]
    nb = int(round(Tc / TW))
    acc = Acc(n, h, N, d.eps, Sc - 1, nb, stride=LATTICE * 2 ** k if spec.get("lattice") else None,
              lat_t=Tc * SQ2 - 2 * h0, keep=keep, mutate=mutate)
    if spec["engine"] == "row":
        planted = planted_q(data(n, h, N, family, A), spec["pert"]) if spec.get("pert") else None
        tv = run_row(d, acc, Sc, planted, rcut)
    else:
        tv = run_diag(d, acc, Sc, np.longdouble if spec["dtype"] == "f16" else np.float64, noise=spec.get("noise", 0) * 2.0 ** -52)
    rec = dict(spec=spec, D=spec["D"], k=k, h=h, N=N, X=X, Tc=Tc, Sc=Sc, amp=A, mutate=mutate, secs=round(time.time() - t0, 1),
               C=float(max(tv[w][:nb].max() for w in ("pp", "mm"))), dead=acc.dead, nonfinite=acc.nonfinite)
    for w in NAMES:
        v, i, j = acc.best[w]
        rec[w] = dict(max=v, i=i, j=j, xp=i * h, xm=j * h, t=(i + j) * h / SQ2, bins=[float(x) for x in acc.bins[w]])
    rec["summed"] = max(rec["A"]["max"], rec["B"]["max"])
    rec["cell"] = max(rec["a"]["max"], rec["b"]["max"])
    return rec, acc


def run_job(name, i226, out, mutate=None):
    spec = jobs()[name]
    if mutate in RUN_MUTATIONS:
        dn.MUT = mutate
    rec, acc = run_slab(spec, amplitude(spec, i226), mutate)
    stem = os.path.join(out, name + (f"@{mutate}" if mutate else ""))
    if acc.lat:
        np.savez_compressed(stem + ".npz", **acc.lat)
    with open(stem + ".json", "w") as fh:
        json.dump(rec, fh)
    print(json.dumps({q: rec[q] for q in ("h", "secs", "C", "summed", "cell", "dead", "nonfinite")}), flush=True)


def i226_record(name, i226):
    path = os.path.join(i226, "runs", name + ".json")
    return json.load(open(path)) if os.path.exists(path) else None


def same_as_i226(rec, old):
    return old is not None and old["h"] == rec["h"] and old["A"] == rec["amp"] and old["Tc"] == rec["Tc"]


# --------------------------------------------------------------------------------------------------------------------
# controls
# --------------------------------------------------------------------------------------------------------------------
def controls(i226, mutate=None):
    ok = True
    J = jobs()
    want = CONTROL_MUTATIONS.get(mutate)
    on = lambda c: want is None or want == c      # noqa: E731

    if on("K4"):
        ok = symbolic(mutate) and ok
    if on("K0"):
        for D in (5, 6):
            for tag in ("st", "sm", "sp", "blo", "bhi", "stq", "sqm", "sqp", "bqlo", "sn256m", "smutpert"):
                name = f"{tag}_D{D}_k{2 if tag == 'smutpert' else 0}"
                spec = J[name]
                rec, _ = run_slab(spec, amplitude(spec, i226), mutate)
                old = i226_record(name, i226)
                diff = abs(rec["C"] - old["max"]) if same_as_i226(rec, old) else float("nan")
                ok = check("K0", f"{name}: max C as #226's record", diff == 0.0, f"{rec['C']:.6e}, diff {diff:.1e}") and ok
    if on("K1"):
        for D in (5, 6):
            for member in ("static", "Sm"):
                spec = dict(D=D, k=0, member=member, engine="row", dtype="f8")
                n, h, family, _, _, _, _ = geometry(spec)
                N = int(round(6.0 / h))
                d = data(n, h, N, family, amplitude(spec, i226))
                res = dn.evolve(d)
                acc = Acc(n, h, N, d.eps, 2 * N, 64, keep=True, mutate=mutate)
                run_row(d, acc, None)
                turned = types.SimpleNamespace(G=res.G.swapaxes(1, 2), d=d)
                for w, edge, grid in (("B", acc.full["B"][N, :], res), ("A", acc.full["A"][:, N], turned)):
                    ref, scale = dn.edge_flux_residual(grid)
                    diff = abs(np.max(np.abs(edge)) - ref) / scale
                    ok = check("K1", f"D{D} {member}: {w} on the edge against dn.edge_flux_residual", diff <= CONTROL_TOL,
                               f"{ref:.6e}, diff/scale {diff:.1e}") and ok
    if on("K2"):
        for D in (5, 6):
            for member in ("static", "Sm"):
                got = {}
                for engine in ("row", "diag"):
                    spec = dict(D=D, k=0, member=member, engine=engine, dtype="f8")
                    _, got[engine] = run_slab(spec, amplitude(spec, i226), mutate, keep=True)
                for w in NAMES:
                    x, y = got["row"].full[w], got["diag"].full[w]
                    same = np.array_equal(np.isnan(x), np.isnan(y))
                    diff = np.nanmax(np.abs(x - y)) / np.nanmax(np.abs(x))
                    ok = check("K2", f"D{D} {member}: {w}, row engine against diagonal engine",
                               same and diff <= CONTROL_TOL and np.isfinite(x).sum() > 1000,
                               f"{int(np.isfinite(x).sum())} nodes, diff {diff:.1e}") and ok
    if on("K3"):
        for D in (5, 6):
            for tag in ("st", "sm", "blo"):
                spec = J[f"{tag}_D{D}_k0"]
                rec, _ = run_slab(spec, amplitude(spec, i226), mutate, rcut=1.5 if mutate == "rcut" else None)
                ok = check("K3", f"{tag}_D{D}_k0: no excised node in the slab", rec["dead"] == 0 and rec["nonfinite"] == 0,
                           f"dead {rec['dead']}, non-finite {rec['nonfinite']}") and ok
    return ok


# --------------------------------------------------------------------------------------------------------------------
# verdicts from the stored runs
# --------------------------------------------------------------------------------------------------------------------
def load(raw):
    R = {}
    for path in glob.glob(os.path.join(raw, "*.json")):
        name = os.path.basename(path)[:-5]
        R[name] = json.load(open(path))
        npz = path[:-5] + ".npz"
        if os.path.exists(npz):
            R[name]["lat"] = dict(np.load(npz))
    return R


def ratios(v):
    return [v[k] / v[k + 1] if v[k] is not None and v[k + 1] is not None else None for k in range(len(v) - 1)]


def fmt(v, f="{:.3e}"):
    return "-" if v is None else f.format(v)


def rms(*x):
    v = np.concatenate([np.ravel(q) for q in x])
    v = v[np.isfinite(v)]
    return float(np.sqrt(np.mean(v ** 2))), len(v)


def predicted(R, D, k, w, mutate=None):
    """R4 at one w in A, B: max |P| on the lattice, max |w_pert - w_clean - P| over it, and the number of nodes."""
    base, pert = R[f"sm_D{D}_k{k}"]["lat"], R[f"smutpert_D{D}_k{k}"]["lat"]
    P = pert["P" + w + ("n" if mutate == "q_exp" else "")]
    diff = pert[w] - base[w] - P
    m = np.isfinite(diff)
    big = float(np.max(np.abs(P[m])))
    return big, float(np.max(np.abs(diff[m]))) / big, int(m.sum())


def plant(raw):
    """The plant runs of S- at k = 2: clean float64, clean binary128, planted."""
    R = load(raw)
    for D in (5, 6):
        print(f"D = {D}, k = 2      summed       at (x+, x-)        per cell     max |C|")
        for name in (f"sm_D{D}_k2", f"sqm_D{D}_k2", f"smutpert_D{D}_k2"):
            q = R[name]
            at = max((q["A"], q["B"]), key=lambda v: v["max"])
            print(f"  {name:16s} {q['summed']:.6e}  ({at['xp']:6.3f}, {at['xm']:6.3f})  {q['cell']:.6e}  {q['C']:.3e}")
        base, pert = R[f"sm_D{D}_k2"], R[f"smutpert_D{D}_k2"]
        print("  planted / clean: " + ", ".join(f"{label} x{pert[q] / base[q]:.3f}" for q, label in (("summed", "summed"), ("cell", "per cell"), ("C", "C"))))
        for w in ("A", "B"):
            big, quot, nodes = predicted(R, D, 2, w)
            print(f"  R4 {w}: max |P| {big:.4e}, max |{w}_pert - {w}_clean - P| / max |P| = {quot:.5f} on {nodes} nodes")


def causes(i226, raw):
    """Where the failing verdicts and control come from. Looked at after the verdicts, so it decides none of them."""
    R = load(raw)
    print("Summed maximum per time bin: the bin's own maximum at k = 0..3, then the ratios of the halvings")
    early = []
    for D in (5, 6):
        for tag in ("sm", "sqm", "blo", "bqlo", "bhi"):
            runs = [R[f"{tag}_D{D}_k{k}"] for k in range(4)]
            bins = [np.maximum(q["A"]["bins"], q["B"]["bins"]) for q in runs]
            width = runs[0]["Tc"] / len(bins[0])
            ends = [(i + 1) * width for i in range(len(bins[0]))]
            early += [bins[k][i] / bins[k + 1][i] for k in range(3) for i, t in enumerate(ends) if t <= 3.5]
            print(f"  {tag} D={D}")
            for i, t in enumerate(ends):
                if t % 2 == 0 or t > runs[0]["Tc"] - 1.5:
                    v = [b[i] for b in bins]
                    print(f"    t < {t:4.1f}  " + " ".join(f"{x:.3e}" for x in v) + "   " + " ".join(f"{a:6.2f}" for a in ratios(v)))
    print(f"  all bins below t = 3.5, all sets above: ratios {min(early):.3f} to {max(early):.3f}")

    print("\nWhere the summed maximum sits at k = 0..3: t, |x| (the throat is at x = 0)")
    for D in (5, 6):
        for tag in ("st", "sm", "sp", "blo", "bqlo", "bhi"):
            at = [max((R[f"{tag}_D{D}_k{k}"][w] for w in "AB"), key=lambda v: v["max"]) for k in range(4)]
            print(f"  {tag:5s} D={D}  " + "  ".join(f"{v['t']:6.3f} {abs(v['xp'] - v['xm']) / math.sqrt(2):5.2f}" for v in at))

    print("\nPer cell on the lattice, split by the ray edge line (a on x+ = 0, b on x- = 0); k = 1, 2, 3 of S -")
    for D in (5, 6):
        for part in ("all", "edge line only", "edge line dropped"):
            N, T = [], []
            for k in (1, 2, 3):
                lo, hi = R[f"sm_D{D}_k{k}"]["lat"], R[f"sqm_D{D}_k{k}"]["lat"]
                d, t = [], []
                for w, axis in (("a", 0), ("b", 1)):
                    edge = np.indices(hi[w].shape)[axis] == 0
                    keep = np.isfinite(lo[w] - hi[w]) & (True if part == "all" else edge if part == "edge line only" else ~edge)
                    d.append((lo[w] - hi[w])[keep])
                    t.append(hi[w][keep])
                N.append(rms(*d)[0])
                T.append(rms(*t)[0])
            p = math.log2((N[2] / T[2]) / (N[0] / T[0])) / 2
            print(f"  D={D} {part:18s} T ratios {T[0] / T[1]:.3f} {T[1] / T[2]:.3f}, N ratios {N[1] / N[0]:.3f} {N[2] / N[1]:.3f}, p = {p:.3f}")

    print("\nThe k = 3 bracket members: #226's bisection points (fate -1 collapse, +1 expansion, t of the event) and T_c")
    for D, path in ((5, "D5_h0.000883883"), (6, "D6_h0.000625")):
        ext = json.load(open(os.path.join(i226, "pstar_ext", path + ".json")))
        points = [json.loads(line) for line in open(os.path.join(i226, "pstar_ext", path + ".points.jsonl"))]
        for side in ("lo", "hi"):
            q, = [q for q in points if q["A"] == ext[side]]
            print(f"  D={D} {side}: fate {q['fate']:+d} at t = {q['T']:.3f}, T_c = {TC['B'][D]}")
            for tag in (("blo", "bqlo") if side == "lo" else ("bhi",)):
                r = R[f"{tag}_D{D}_k3"]
                print(f"       {tag}_D{D}_k3: excised {r['dead']}, max |C| {r['C']:.3e}, summed {r['summed']:.3e}")


def analyze(i226, raw, mutate=None):
    R = load(raw)
    ok = True
    missing = sorted(set(jobs()) - set(R))
    ok = check("ALL", f"all {len(jobs())} runs present", not missing, f"missing {missing[:4]}" if missing else "") and ok
    if mutate in RUN_MUTATIONS:
        rerun = [f"sm_D{D}_k{k}" for D in (5, 6) for k in range(3)]
        absent = [name for name in rerun if f"{name}@{mutate}" not in R]
        if absent:
            sys.exit(f"mutated runs absent: {absent}")
        R.update({name: R[f"{name}@{mutate}"] for name in rerun})
    get = lambda name, q: R[name][q] if name in R else None      # noqa: E731
    for D in (5, 6):
        for q, label in (("summed", "summed maximum, max |A|, |B|"), ("cell", "per-cell maximum, max |a|, |b|"), ("C", "max |C|")):
            print(f"\nD = {D}: {label}\n  set      " + "".join(f"  k={k}      " for k in range(4)) + "  ratios of the halvings")
            for tag in ("st", "stq", "sm", "sqm", "sp", "sqp", "blo", "bqlo", "bhi"):
                v = [get(f"{tag}_D{D}_k{k}", q) for k in range(4)]
                print(f"  {tag:6s} " + "  ".join(f"{fmt(x):>10s}" for x in v) + "   " + ", ".join(fmt(x, "{:.3f}") for x in ratios(v)))

    print("\nR1: every halving of the summed maximum within [%.3f, %.3f], float64" % BAND)
    for D in (5, 6):
        for tag in (("sm",) if mutate in RUN_MUTATIONS else ("sm", "sp", "blo", "bhi")):
            v = [get(f"{tag}_D{D}_k{k}", "summed") for k in range(3 if mutate in RUN_MUTATIONS else 4)]
            rr = ratios(v)
            good = all(x is not None and BAND[0] <= x <= BAND[1] for x in rr)
            ok = check("R1", f"{tag} D={D}", good, ", ".join(fmt(x, "{:.3f}") for x in rr)) and ok
    if mutate in RUN_MUTATIONS:
        return ok

    print("\nR2: noise a = 256, S-, k = 2: the summed maximum rises by less than max |C|")
    for D in (5, 6):
        for k, amps in ((0, (1, 16, 256)), (2, (1, 16, 256)), (3, (256,))):
            for a in amps:
                base, noisy = R[f"sm_D{D}_k{k}"], R[f"sn{a}m_D{D}_k{k}"]
                s = noisy["summed"] * (1000 if mutate == "scale_lift" else 1) / base["summed"]
                c, x = noisy["cell"] / base["cell"], noisy["C"] / base["C"]
                line = f"D={D} k={k} a={a}: summed x{s:.3f}, per cell x{c:.3f}, C x{x:.3f}"
                if k == 2 and a == 256:
                    ok = check("R2", line, s < x) and ok
                else:
                    print(f"     {line}")

    print("\nR3: ray_pert 1e-7, S-, k = 2: the summed maximum rises by more than x%.1f" % R3_LIFT)
    for D in (5, 6):
        for k in (2, 3):
            base = R[f"sm_D{D}_k{k}"]
            pert = base if mutate == "no_pert" else R[f"smutpert_D{D}_k{k}"]
            s, c, x = [pert[q] / base[q] for q in ("summed", "cell", "C")]
            line = f"D={D} k={k}: summed x{s:.3f}, per cell x{c:.3f}, C x{x:.3f}"
            if k == 2:
                ok = check("R3", line, s > R3_LIFT) and ok
            else:
                print(f"     {line}")

    print("\nR4: on the lattice, max |A_pert - A_clean - P_A| <= %.2f max |P_A|, the same for B" % R4_TOL)
    for D in (5, 6):
        for k in (2, 3):
            for w in ("A", "B"):
                big, quot, nodes = predicted(R, D, k, w, mutate)
                line = f"D={D} k={k} {w}: max|P| {big:.3e}, quotient {quot:.4f}, {nodes} nodes"
                if k == 2:
                    ok = check("R4", line, quot <= R4_TOL and nodes > 1000) and ok
                else:
                    print(f"     {line}")

    print("\nR5: roundoff over truncation on the lattice, S-, k = 1, 2, 3; p = log2[(N/T)_3 / (N/T)_1] / 2")
    for D in (5, 6):
        for label, (u, v), band in (("summed", ("A", "B"), R5_SUMMED), ("per cell", ("a", "b"), R5_CELL)):
            if mutate == "swap_forms":
                band = R5_CELL if label == "summed" else R5_SUMMED
            q, cells = [], []
            for k in (1, 2, 3):
                lo, hi = R[f"sm_D{D}_k{k}"]["lat"], R[f"sqm_D{D}_k{k}"]["lat"]
                N, cnt = rms(lo[u] - hi[u], lo[v] - hi[v])
                T, _ = rms(hi[u], hi[v])
                q.append(N / T)
                cells.append(f"N {N:.3e} T {T:.3e} ({cnt})")
            p = math.log2(q[2] / q[0]) / 2
            above = p > band[0] if band == R5_CELL else p >= band[0]
            ok = check("R5", f"D={D} {label}: p = {p:.3f} in {band}", above and p <= band[1], "; ".join(cells)) and ok

    print("\nK0, K3 over the stored runs")
    for D in (5, 6):
        names = [n for n in R if "@" not in n and R[n]["D"] == D]
        have = [(n, i226_record(n, i226)) for n in names]
        have = [(n, o) for n, o in have if o is not None]
        differ = [n for n, o in have if not same_as_i226(R[n], o) or R[n]["C"] != o["max"]]
        ok = check("K0", f"D={D}: max C equals #226's record", not differ and len(have) == SHARED,
                   f"{len(have)} of {len(names)} runs have a record, {len(differ)} differ {differ[:4]}") and ok
        bad = [n for n in names if R[n]["dead"] or R[n]["nonfinite"]]
        ok = check("K3", f"D={D}: no excised or non-finite node", not bad and names, f"{len(names)} runs, bad {bad[:4]}") and ok
    return ok


def cost(spec):
    """Seconds on one rpi5 core, a guess from #226's costs per cell."""
    n, h, family, Tc, X, N, Sc = geometry(spec)
    cells = min(Sc, N) ** 2 / 2 + max(0, Sc - N) * N
    if spec["engine"] == "row":
        return 0.6e-6 * N * min(N, Sc) + 5.0
    return (10e-6 if spec["dtype"] == "f16" else 2.5e-6) * cells + 5.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["symbolic", "controls", "run", "plant", "analyze", "causes", "jobs"])
    ap.add_argument("--job")
    ap.add_argument("--i226")
    ap.add_argument("--out")
    ap.add_argument("--raw")
    ap.add_argument("--mutate", choices=sorted(set(CONTROL_MUTATIONS) | set(ANALYZE_MUTATIONS)))
    args = ap.parse_args()
    if args.cmd == "symbolic":
        sys.exit(0 if symbolic(args.mutate) else 1)
    if args.cmd == "controls":
        sys.exit(0 if controls(args.i226, args.mutate) else 1)
    if args.cmd == "run":
        run_job(args.job, args.i226, args.out, args.mutate)
        return
    if args.cmd == "plant":
        return plant(args.raw)
    if args.cmd == "causes":
        return causes(args.i226, args.raw)
    if args.cmd == "analyze":
        sys.exit(0 if analyze(args.i226, args.raw, args.mutate) else 1)
    for name, spec in sorted(jobs().items(), key=lambda kv: cost(kv[1])):
        print(f"{name} {cost(spec):.0f}")


if __name__ == "__main__":
    main()
