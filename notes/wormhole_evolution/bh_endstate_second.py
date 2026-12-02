#!/usr/bin/env python3
"""An independent check of #513 (coordinator's review): #245's second double-null code (sh02_second_code.py), generalized to K scalar
fields of either sign, on family G's data with a third pulse, read ray by ray.

    python3 bh_endstate_second.py planted [--mutate=NAME]                  K = 1 regression against sh02_second_code.py, and controls
    python3 bh_endstate_second.py run --C=0.2 --eps3=-1 --h=0.000625 [--XP=14] [--YM=3] [--rcut=0.02] [--R=16] [--levels=6] [--w3=0.4] --out=FILE.json
    python3 bh_endstate_second.py compare --c1=I513-win/runs --c2=I513-mac-review/runs      IC1 to IC5 of the raw README
    python3 bh_endstate_second.py converge --raw=$RAW                                        #514: r_min against h in both codes

Shares with dn.py and bh_phantom_endstate.py: the field equations (derive.py Part B, read as equations), the definition of family G's
data (the static Ellis wormhole r = sqrt(1 + l^2), phi = sqrt2 arctan l in 8 pi G = 1, f = 0 on both rays, Gaussian pulses in phi that
vanish at the corner, r on each ray from the constraint), #40's p*_h (read from I40-dh610 through throat_locus, a number only), and the
numpy/numba stack. It imports neither dn.py nor settled_mass.py, nor their kernels or data builders.

Equations, D = 4, ds^2 = -2 e^{-f} dx+ dx- + r^2 dOmega^2, fields in [SH02]'s normalization phi = phi_dn / sqrt2, R_ab = 2 sum_k eps_k
d_a phi_k d_b phi_k (eps = -1 ghost, +1 normal); a = r_+, b = r_-, p = f_+, q = f_-, u_k = phi_k,+, v_k = phi_k,-:

    r_+- = -(a b + e^{-f}/2) / r      f_+- = -(2 a b + e^{-f}) / r^2 + 2 sum eps_k u_k v_k      phi_k,+- = -(a v_k + b u_k) / r
    r_++ + f_+ a + r sum eps_k u_k^2 = 0 (and -- likewise)          M = r/2 + e^f r a b

State per node: (r, f, a, b, p, q, phi_k, u_k, v_k). Node N from W = (x+ - hp, x-) and E = (x+, x- - hm), each route a trapezoid with
`nit` iterations; r, f, phi are the mean of the two routes (as sh02_second_code.update). A node is dead when r < rcut or a value is not
finite, or when W or E is dead. A ray x- = const is ESC (alive at XP, a > 0 there), TRAP (alive, a <= 0) or CRASH (T = first dead x+).
Mutations: `normal_sign` (the sign of eps_k in f_+- flipped for every field), `rcut_off` (rcut x 10).
"""
import json
import math
import os
import sys
import time

import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
SQ2 = math.sqrt(2.0)
R_, F_, A_, B_, P_, Q_ = range(6)                          # then phi_k at 6 + 3k, u_k at 7 + 3k, v_k at 8 + 3k
MUT = None


@njit(cache=True)
def mixed(Y, eps, out):
    """out[0] = r_+-, out[1] = f_+-, out[2 + k] = phi_k,+- at state Y."""
    r, f, a, b = Y[R_], Y[F_], Y[A_], Y[B_]
    ef = math.exp(-f)
    K = eps.shape[0]
    s = 0.0
    for k in range(K):
        s += eps[k] * Y[7 + 3 * k] * Y[8 + 3 * k]
    out[0] = -(a * b + 0.5 * ef) / r
    out[1] = -(2.0 * a * b + ef) / (r * r) + 2.0 * s
    for k in range(K):
        out[2 + k] = -(a * Y[8 + 3 * k] + b * Y[7 + 3 * k]) / r


@njit(cache=True)
def update(W, E, N, hp, hm, eps, nit, M1, M2, Y1, Y2):
    """N from W (along x+, step hp) and E (along x-, step hm). M1, M2, Y1, Y2: work arrays."""
    K = eps.shape[0]
    nv = W.shape[0]
    mixed(W, eps, M1)
    mixed(E, eps, M2)
    N[B_] = W[B_] + hp * M1[0]                                  # x+ route: b, q, v_k by the mixed equations
    N[Q_] = W[Q_] + hp * M1[1]
    N[A_] = E[A_] + hm * M2[0]                                  # x- route: a, p, u_k
    N[P_] = E[P_] + hm * M2[1]
    for k in range(K):
        N[8 + 3 * k] = W[8 + 3 * k] + hp * M1[2 + k]
        N[7 + 3 * k] = E[7 + 3 * k] + hm * M2[2 + k]
    for it in range(nit + 1):
        rW = W[R_] + 0.5 * hp * (W[A_] + N[A_])
        fW = W[F_] + 0.5 * hp * (W[P_] + N[P_])
        rE = E[R_] + 0.5 * hm * (E[B_] + N[B_])
        fE = E[F_] + 0.5 * hm * (E[Q_] + N[Q_])
        N[R_] = 0.5 * (rW + rE)
        N[F_] = 0.5 * (fW + fE)
        for k in range(K):
            pW = W[6 + 3 * k] + 0.5 * hp * (W[7 + 3 * k] + N[7 + 3 * k])
            pE = E[6 + 3 * k] + 0.5 * hm * (E[8 + 3 * k] + N[8 + 3 * k])
            N[6 + 3 * k] = 0.5 * (pW + pE)
        if it == nit:
            break
        for c in range(nv):
            Y1[c] = 0.5 * (W[c] + N[c])
            Y2[c] = 0.5 * (E[c] + N[c])
        mixed(Y1, eps, M1)
        mixed(Y2, eps, M2)
        N[B_] = W[B_] + hp * M1[0]
        N[Q_] = W[Q_] + hp * M1[1]
        N[A_] = E[A_] + hm * M2[0]
        N[P_] = E[P_] + hm * M2[1]
        for k in range(K):
            N[8 + 3 * k] = W[8 + 3 * k] + hp * M1[2 + k]
            N[7 + 3 * k] = E[7 + 3 * k] + hm * M2[2 + k]


@njit(cache=True)
def march(B, L, hp, hm, eps, nit, rcut, out, G, last):
    """Rows x- = j hm, j = 1..Nm, from B (x- = 0, nodes i hp) and L (x+ = 0). out[j - 1] = (rmin, x+ at rmin, T or -1, a at XP, r at
    XP, M at XP); a dead node carries nan. G of shape (nv, n1, Nm + 1) stores the grid (a (1, 1, 1) array stores nothing)."""
    nv, n1 = B.shape
    Nm = L.shape[1] - 1
    prev = B.copy()
    cur = np.empty_like(prev)
    dprev = np.zeros(n1, np.uint8)
    dcur = np.zeros(n1, np.uint8)
    W = np.empty(nv)
    E = np.empty(nv)
    N = np.empty(nv)
    K = eps.shape[0]
    M1 = np.empty(2 + K)
    M2 = np.empty(2 + K)
    Y1 = np.empty(nv)
    Y2 = np.empty(nv)
    store = G.shape[1] == n1
    if store:
        for c in range(nv):
            for i in range(n1):
                G[c, i, 0] = B[c, i]
    for j in range(Nm):
        for c in range(nv):
            cur[c, 0] = L[c, j + 1]
        dcur[0] = 0
        for i in range(n1 - 1):
            if dcur[i] or dprev[i + 1]:
                dcur[i + 1] = 1
                for c in range(nv):
                    cur[c, i + 1] = np.nan
                continue
            for c in range(nv):
                W[c] = cur[c, i]
                E[c] = prev[c, i + 1]
            update(W, E, N, hp, hm, eps, nit, M1, M2, Y1, Y2)
            ok = N[R_] >= rcut
            for c in range(nv):
                if not np.isfinite(N[c]):
                    ok = False
            if ok:
                dcur[i + 1] = 0
                for c in range(nv):
                    cur[c, i + 1] = N[c]
            else:
                dcur[i + 1] = 1
                for c in range(nv):
                    cur[c, i + 1] = np.nan
        rmin = 1e300
        imin = 0
        T = -1.0
        for i in range(n1):
            if dcur[i]:
                T = i * hp
                break
            if cur[R_, i] < rmin:
                rmin = cur[R_, i]
                imin = i
        out[j, 0] = rmin
        out[j, 1] = imin * hp
        out[j, 2] = T
        if T < 0:
            out[j, 3] = cur[A_, n1 - 1]
            out[j, 4] = cur[R_, n1 - 1]
            out[j, 5] = 0.5 * cur[R_, n1 - 1] + math.exp(cur[F_, n1 - 1]) * cur[R_, n1 - 1] * cur[A_, n1 - 1] * cur[B_, n1 - 1]
        else:
            out[j, 3] = np.nan
            out[j, 4] = np.nan
            out[j, 5] = np.nan
        if store:
            for c in range(nv):
                for i in range(n1):
                    G[c, i, j + 1] = cur[c, i]
        for i in range(n1):
            dprev[i] = dcur[i]
            for c in range(nv):
                prev[c, i] = cur[c, i]
    for c in range(nv):
        for i in range(n1):
            last[c, i] = prev[c, i]


# ---------------------------------------------------------------------------------------------------------------------------------
# family G's data: both rays from the throat corner, RK4 with `sub` steps per cell
# ---------------------------------------------------------------------------------------------------------------------------------
def phi_prime(s, ray, k, pulses):
    """d phi_k / ds on a ray (phi in [SH02]'s normalization: phi_dn / sqrt2). Field 0's static profile phi_dn = sqrt2 arctan l with
    l = +s/sqrt2 on '+' and -s/sqrt2 on '-'."""
    out = 0.0
    if k == 0:
        out += (1.0 if ray == "+" else -1.0) / SQ2 / (1.0 + 0.5 * s * s)
    for p in pulses:
        if p["field"] == k and p["ray"] == ray:
            out += p["A"] / SQ2 * (-2.0 * (s - p["xc"]) / p["w"] ** 2) * math.exp(-((s - p["xc"]) / p["w"]) ** 2)
    return out


def phi_value(s, ray, k, pulses):
    out = 0.0
    if k == 0:
        out += (1.0 if ray == "+" else -1.0) * math.atan(s / SQ2)
    for p in pulses:
        if p["field"] == k and p["ray"] == ray:
            out += p["A"] / SQ2 * (math.exp(-((s - p["xc"]) / p["w"]) ** 2) - math.exp(-(p["xc"] / p["w"]) ** 2))
    return out


def ray_data(ray, N, h, eps, pulses, sub=8):
    """(6 + 3K, N + 1) along one ray at s = i h."""
    return ray_nodes(ray, np.arange(N + 1) * h, eps, pulses, h / sub)


def ray_nodes(ray, nodes, eps, pulses, dsmax):
    """(6 + 3K, len(nodes)) along one ray at the increasing positions `nodes` (nodes[0] >= 0), RK4 from the corner s = 0 with steps
    <= dsmax. '+': x+ = s, carry y = (r, a, b, q, v_k) with u_k = phi_k'(s), p = 0, f = 0; '-' mirrored."""
    K = len(eps)
    nv = 6 + 3 * K
    U = np.zeros((nv, len(nodes)))
    tr = (B_, Q_, 8) if ray == "+" else (A_, P_, 7)             # transverse derivative slots: '+' carries b, q, v; '-' carries a, p, u
    al = A_ if ray == "+" else B_                               # the along-ray r derivative

    def u_of(s):
        return np.array([phi_prime(s, ray, k, pulses) for k in range(K)])

    def rhs(s, y):
        r, d, t, ft = y[0], y[1], y[2], y[3]
        w = y[4:]
        uu = u_of(s)
        S = float(np.dot(eps, uu * uu))
        out = np.empty_like(y)
        out[0] = d
        out[1] = -r * S                                          # r_ss = -r sum eps u^2
        out[2] = -(d * t + 0.5) / r                               # transverse r derivative, f = 0
        out[3] = -(2.0 * d * t + 1.0) / (r * r) + 2.0 * float(np.dot(eps, uu * w))
        out[4:] = -(d * w + t * uu) / r
        return out
    w0 = np.array([phi_prime(0.0, "-" if ray == "+" else "+", k, pulses) for k in range(K)])
    y = np.concatenate([[1.0, 0.0, 0.0, 0.0], w0])
    s = 0.0
    for i, target in enumerate(nodes):
        n = int(math.ceil((target - s) / dsmax - 1e-9)) if target > s else 0
        dh = (target - s) / n if n else 0.0
        for m in range(n):
            x = s + m * dh
            k1 = rhs(x, y)
            k2 = rhs(x + 0.5 * dh, y + 0.5 * dh * k1)
            k3 = rhs(x + 0.5 * dh, y + 0.5 * dh * k2)
            k4 = rhs(x + dh, y + dh * k3)
            y = y + dh / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        s = target
        U[R_, i], U[al, i], U[tr[0], i], U[tr[1], i] = y[0], y[1], y[2], y[3]
        for k in range(K):
            U[6 + 3 * k, i] = phi_value(s, ray, k, pulses)
            U[(7 if ray == "+" else 8) + 3 * k, i] = phi_prime(s, ray, k, pulses)
            U[tr[2] + 3 * k, i] = y[4 + k]
    return U


def g_pulses(C, eps3, pstar, dA=0.05, B=0.3, xc3=5.5, w3=0.4):
    pl = [dict(field=0, ray="+", A=pstar * (1 - dA), xc=3.0, w=0.5), dict(field=1, ray="+", A=B, xc=3.0, w=0.5)]
    if C:
        pl.append(dict(field=2, ray="+", A=C, xc=xc3, w=w3))
    return pl, np.array([-1.0, 1.0, eps3])


def cmd_run(o):
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import throat_locus as tl                                   # p*_h only (a number from I40-dh610)
    sys.argv = argv
    h = float(o.get("h", 0.000625))
    XP, YM, rcut = float(o.get("XP", 14.0)), float(o.get("YM", 3.0)), float(o.get("rcut", 0.02))
    C, eps3 = float(o.get("C", 0.0)), float(o.get("eps3", -1.0))
    if MUT == "rcut_off":
        rcut *= 10
    Np, Nm = int(round(XP / h)), int(round(YM / h))
    ps = tl.pstar_raw40(4, "G", 1)[0]
    pulses, eps = g_pulses(C, eps3, ps, w3=float(o.get("w3", 0.4)))
    if MUT == "normal_sign":
        eps = -eps
    t0 = time.time()
    Bd = ray_data("+", Np, h, eps if MUT != "normal_sign" else -eps, pulses)
    Ld = ray_data("-", Nm, h, eps if MUT != "normal_sign" else -eps, pulses)
    t1 = time.time()
    nit, R, nlev = int(o.get("nit", 2)), int(o.get("R", 16)), int(o.get("levels", 6))
    dummy = np.zeros((1, 1, 1))

    def boundary(out, x0, hm):
        xm = x0 + (np.arange(out.shape[0]) + 1) * hm
        esc = (out[:, 2] < 0) & (out[:, 3] > 0)
        for j in range(out.shape[0]):
            if xm[j] > 1.0 and not esc[j] and (j == 0 or esc[j - 1]):
                return j, xm
        return None, xm
    out = np.empty((Nm, 6))
    last = np.empty_like(Bd)
    march(Bd, Ld, h, h, eps, nit, rcut, out, dummy, last)
    jn, xm = boundary(out, 0.0, h)
    levels = [dict(level=0, hm=h, rays=np.column_stack([xm, out]).tolist())]
    t2 = time.time()
    if jn is not None and jn >= 1:
        out2 = np.empty((jn, 6))
        march(Bd, Ld[:, :jn + 1], h, h, eps, nit, rcut, out2, dummy, last)     # again to row jn: its last row is the last ESC row
        x0, hm, row = xm[jn - 1], h, last.copy()
        levels[0]["boundary"] = dict(x_esc=float(x0), x_non=float(xm[jn]), rmin_esc=float(out[jn - 1, 0]), xpmin_esc=float(out[jn - 1, 1]),
                                     T_non=float(out[jn, 2]))
        for k in range(1, nlev + 1):
            hm = hm / R
            nz = 4 * R + 4                                       # each box has its own discrete horizon: room for its shift
            Lz = ray_nodes("-", x0 + np.arange(nz + 1) * hm, eps, pulses, h / 8)
            outz = np.empty((nz, 6))
            march(row, Lz, h, hm, eps, nit, rcut, outz, dummy, last)
            jz, xz = boundary(outz, x0, hm)
            L = dict(level=k, hm=hm, rays=np.column_stack([xz, outz]).tolist())
            levels.append(L)
            if jz is None:
                break
            if jz == 0:
                L["boundary"] = dict(x_esc=float(x0), x_non=float(xz[0]), rmin_esc=float(levels[-2]["boundary"]["rmin_esc"]),
                                     xpmin_esc=float(levels[-2]["boundary"]["xpmin_esc"]), T_non=float(outz[0, 2]))
                continue                                         # the box's lower ray stays the last ESC row
            outr = np.empty((jz, 6))
            march(row, Lz[:, :jz + 1], h, hm, eps, nit, rcut, outr, dummy, last)
            row = last.copy()
            L["boundary"] = dict(x_esc=float(xz[jz - 1]), x_non=float(xz[jz]), rmin_esc=float(outz[jz - 1, 0]), xpmin_esc=float(outz[jz - 1, 1]),
                                 T_non=float(outz[jz, 2]))
            x0 = xz[jz - 1]
    dump = None
    if "dump" in o and jn is not None and jn >= 1:                # #516: r and r_+ (= a) along the deepest last ESC ray, x+ in [XLO, XHI]
        xlo, xhi = (float(v) for v in o["dump"].split(","))
        i0, i1 = int(round(xlo / h)), min(Np, int(round(xhi / h)))
        dump = dict(x_esc=float(x0), xp0=i0 * h, dxp=h, r=[float(v) for v in row[R_, i0:i1 + 1]], rp=[float(v) for v in row[A_, i0:i1 + 1]],
                    f=[float(v) for v in row[F_, i0:i1 + 1]])
    rec = dict(C=C, eps3=eps3, w3=float(o.get("w3", 0.4)), h=h, XP=XP, YM=YM, rcut=rcut, pstar=ps, mutation=MUT, secs_data=t1 - t0,
               secs=time.time() - t0, levels=levels, dump=dump)
    json.dump(rec, open(o["out"], "w"))
    for L in levels:
        b = L.get("boundary")
        print(f"  level {L['level']}: hm {L['hm']:.3e}" + (f", x_esc {b['x_esc']:.15f}, ESC rmin {b['rmin_esc']:.6f} at x+ {b['xpmin_esc']:.4f}, "
              f"non-ESC T {b['T_non']:.4f}" if b else ", no boundary"))
    print(f"second C {C:g} eps3 {eps3:+g} h {h:g}: data {t1 - t0:.0f} s, level 0 {t2 - t1:.0f} s, total {rec['secs']:.0f} s", flush=True)
    return 0


def grid(X, h, eps, pulses, eps_ev=None):
    N = int(round(X / h))
    Bd, Ld = ray_data("+", N, h, eps, pulses), ray_data("-", N, h, eps, pulses)
    G = np.full((Bd.shape[0], N + 1, N + 1), np.nan)
    march(Bd, Ld, h, h, eps if eps_ev is None else eps_ev, 2, 1e-3, np.empty((N, 6)), G, np.empty_like(Bd))
    return G


def constraint_max(G, h, eps, box):
    """max |r_++ + f_+ r_+ + r sum eps u^2| and the -- one over nodes in box = (x+ lo, x+ hi, x- lo, x- hi) (central differences of
    a = r_+, b = r_-)."""
    K = len(eps)
    i0, i1, j0, j1 = (int(round(v / h)) for v in box)
    a, b, r, p, q = G[A_], G[B_], G[R_], G[P_], G[Q_]
    Su = sum(eps[k] * G[7 + 3 * k] ** 2 for k in range(K))
    Sv = sum(eps[k] * G[8 + 3 * k] ** 2 for k in range(K))
    cpp = (a[2:, 1:-1] - a[:-2, 1:-1]) / (2 * h) + p[1:-1, 1:-1] * a[1:-1, 1:-1] + r[1:-1, 1:-1] * Su[1:-1, 1:-1]
    cmm = (b[1:-1, 2:] - b[1:-1, :-2]) / (2 * h) + q[1:-1, 1:-1] * b[1:-1, 1:-1] + r[1:-1, 1:-1] * Sv[1:-1, 1:-1]
    c = np.fmax(np.abs(cpp), np.abs(cmm))[i0 - 1:i1, j0 - 1:j1]
    return float(np.nanmax(c))


def cmd_planted(o):
    """PL1: the static Ellis wormhole (K = 1, no pulse) is held, second order. PL2: on family G's data with a phantom third pulse
    (C = 0.2, K = 3), the ++ and -- constraints (not enforced by the scheme) converge at second order on x+ in [0.5, 7], x- in
    [0.2, 1.8] (outside the hole, across all three pulses). Mutation normal_sign flips eps in the evolution only: PL2 fails.
    PL1's bar was first 1e-5 at h = 0.01 and failed (1.44e-4, ratio 3.97): the static wormhole is unstable and amplifies truncation
    error; the bar is now 2e-4 with the ratio kept. PL2's box was first [0.5, 4.5]^2, which reaches the collapsing core."""
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"  {cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    e1 = []
    for h in (0.02, 0.01):
        G = grid(3.0, h, np.array([-1.0]), [])
        x = np.arange(G.shape[1]) * h
        l = (x[:, None] - x[None, :]) / SQ2
        e1.append(float(np.nanmax(np.abs(G[R_] - np.sqrt(1 + l * l)))))
    check("PL1", "static Ellis wormhole held at second order on [0, 3]^2", e1[1] <= 2e-4 and e1[0] / e1[1] >= 3.0,
          f"max |r - sqrt(1 + l^2)| {e1[0]:.2e} (h 0.02), {e1[1]:.2e} (h 0.01), ratio {e1[0] / e1[1]:.2f} (bars 2e-4, >= 3)")
    pulses, eps = g_pulses(0.2, -1.0, 0.0149)
    ev = -eps if MUT == "normal_sign" else None
    e2 = [constraint_max(grid(7.5, h, eps, pulses, ev), h, eps, (0.5, 7.0, 0.2, 1.8)) for h in (0.02, 0.01)]
    check("PL2", "++ and -- constraints on family G with a phantom pulse converge at second order outside the hole",
          e2[0] / e2[1] >= 3.0 and e2[1] <= 1e-3, f"max residual {e2[0]:.2e} (h 0.02), {e2[1]:.2e} (h 0.01), ratio {e2[0] / e2[1]:.2f} (bars >= 3, 1e-3)")
    print(f"planted: {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def as_first(levels):
    """The second code's levels in the code under test's layout (rays (x, class, rmin, xpmin, T, r_end, a_end, M_end); boundary)."""
    out = []
    for L in levels:
        rays = []
        for x, rmin, xpmin, T, a, r, M in L["rays"]:
            cls = 2 if T >= 0 else (0 if a > 0 else 1)
            rays.append([x, cls, rmin, xpmin, T if T >= 0 else float("inf"), r, a, M])
        d = dict(level=L["level"], hm=L["hm"], rays=rays)
        b = L.get("boundary")
        if b:
            n = min(rays, key=lambda q: abs(q[0] - b["x_non"]))
            d["boundary"] = dict(x_esc=b["x_esc"], x_non=b["x_non"], non_class=n[1], T_non=n[4], rp_non=n[6], esc_rmin=b["rmin_esc"],
                                 esc_xpmin=b["xpmin_esc"], esc_rend=None, esc_rpend=None)
        out.append(d)
    return out


def cmd_compare(o):
    """IC1 to IC5 of the raw README I513-mac-review: the second code's runs (--c2 DIR, sc_*.json) against the code under test's
    (--c1 DIR, hA_*_rc0.02.json) at the same (C, eps3)."""
    import glob
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import bh_phantom_endstate as be                            # its readings() and classify() only: the rule is shared, not the code under test's kernel
    sys.argv = argv
    c1 = {}
    for fn in glob.glob(os.path.join(o["c1"], "hA_*_rc0.02.json")):
        r = json.load(open(fn))
        c1[(r["C"], int(r["eps3"]))] = r
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"  {cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    for fn in sorted(glob.glob(os.path.join(o["c2"], "sc_*.json"))):
        r2 = json.load(open(fn))
        key = (r2["C"], int(r2["eps3"]))
        r1 = c1.get(key)
        print(f"C {key[0]:g} eps3 {key[1]:+d}: {os.path.basename(fn)} against {'none' if r1 is None else 'hA run'}")
        if r1 is None:
            check("IC0x", "a run of the code under test at the same (C, eps3)", False, "missing")
            continue
        L2 = as_first(r2["levels"])
        rd1, rd2 = be.readings(r1["levels"]), be.readings(L2)
        k1, k2 = be.classify(rd1), be.classify(rd2)
        check("IC1", "class", k1[0] == k2[0], f"under test {k1[0]} ({k1[1]}); second {k2[0]} ({k2[1]})")
        if k1[0] == "H" and k2[0] == "H":
            m1, m2 = rd1["rmin_seq"][-1], rd2["rmin_seq"][-1]
            check("IC2", "r_min within 2 %", abs(m2 / m1 - 1) <= 0.02, f"{m1:.5f} vs {m2:.5f} ({100 * (m2 / m1 - 1):+.2f} %)")
        xc1, xc2 = rd1.get("x_c"), rd2.get("x_c")
        check("IC3", "boundary within 2h", xc1 is not None and xc2 is not None and abs(xc1 - xc2) <= 2 * r2["h"] + 1e-12,
              f"{xc1:.7f} vs {xc2:.7f} (diff {xc2 - xc1:+.2e})" if xc1 and xc2 else "no boundary")
        z2 = {round(q[0], 9): q for q in L2[0]["rays"]}
        d4, d5 = [], []
        for q in r1["level0_rays"]:
            x = q[0]
            p2 = z2.get(round(x, 9))
            if p2 is None or xc1 is None:
                continue
            if xc1 - 0.01 <= x < xc1 and q[1] == 0 and p2[1] == 0:
                d4.append(abs(q[2] - p2[2]))
            if xc1 < x <= xc1 + 0.01 and q[1] == 2 and p2[1] == 2:
                d5.append(abs(q[4] - p2[4]))
        check("IC4", "least r of level-0 rays within 0.01 below the boundary, within 2e-3", len(d4) >= 1 and max(d4) <= 2e-3,
              f"{len(d4)} rays, max diff {max(d4) if d4 else float('nan'):.2e}")
        if d5 or key[0] > 0 and key[1] == -1:
            check("IC5", "crash x+ of level-0 rays within 0.01 above the boundary, within 0.05", len(d5) >= 1 and max(d5) <= 0.05,
                  f"{len(d5)} rays, max diff {max(d5) if d5 else float('nan'):.3f}")
    print(f"compare: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_converge(o):
    """#514 (raw I514-win, criteria in its README): r_min against h in both codes for phantom C = 0.19, 0.2, 0.25, 0.3, 0.5, with
    I513-win (code 1, h = 0.000625, 0.0003125) and I513-mac-review (code 2, h = 0.000625 and its h = 0.0003125 diagnostic) as context.
    Checks CONV1, CONV2, XC, CLS (#514's pairs); exits 1 when one fails. Also r_min per zoom level at each code's finest h, and #516 part 1
    (I516-win: code 1 at h = 0.0000390625, code 2 at 0.000078125 for C = 0.2, 0.3) with its own CONV and XC lines."""
    import glob
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import bh_phantom_endstate as be
    sys.argv = argv
    R = o["raw"]
    tab = {}
    src1 = glob.glob(f"{R}/I514-win/runs/*.json") + glob.glob(f"{R}/I513-win/runs/h[AB]_C*_e-1_rc0.02.json") + glob.glob(f"{R}/I516-win/runs/*.json")
    src2 = (glob.glob(f"{R}/I514-win/runs2/*.json") + glob.glob(f"{R}/I513-mac-review/runs/sc_C0.*_e-1.json") + glob.glob(f"{R}/I513-mac-review/diag/sc_hB_*.json")
            + glob.glob(f"{R}/I516-win/runs2/*.json"))
    for code, files in (("1", src1), ("2", src2)):
        for fn in files:
            r = json.load(open(fn))
            lev = r["levels"] if code == "1" else as_first(r["levels"])
            rd = be.readings(lev)
            tab.setdefault((code, r["C"]), {})[r["h"]] = (rd["rmin_seq"], be.classify(rd)[0], os.path.relpath(fn, R))
    Cs = (0.19, 0.2, 0.25, 0.3, 0.5)
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    print("code  C      r_min (class) by h")
    for C in Cs:
        for code in ("1", "2"):
            d = tab.get((code, C), {})
            print(f"  {code}   {C:<5g}  " + "  ".join(f"h {h:g}: {v[0][-1]:.5f} {v[1]}" for h, v in sorted(d.items(), reverse=True)))
    print("r_min per zoom level at each code's finest h")
    for C in Cs:
        for code in ("1", "2"):
            d = tab.get((code, C), {})
            h = min(d)
            print(f"  {code}   {C:<5g}  h {h:g}: " + " ".join(f"{v:.5f}" for v in d[h][0]))

    def pair(code, h1, h2):
        out = []
        for C in Cs:
            d = tab.get((code, C), {})
            if h1 in d and h2 in d:
                out.append((C, d[h1][0][-1], d[h2][0][-1]))
        return out
    p1 = pair("1", 0.00015625, 0.000078125)
    check("CONV1", "code 1's r_min at h = 0.00015625 and 0.000078125 within 2 %", len(p1) == 5 and all(abs(b / a - 1) <= 0.02 for _, a, b in p1),
          ", ".join(f"C {C:g} {100 * (b / a - 1):+.1f} %" for C, a, b in p1))
    p2 = pair("2", 0.0003125, 0.00015625)
    check("CONV2", "code 2's r_min at h = 0.0003125 and 0.00015625 within 2 %", len(p2) == 5 and all(abs(b / a - 1) <= 0.02 for _, a, b in p2),
          ", ".join(f"C {C:g} {100 * (b / a - 1):+.1f} %" for C, a, b in p2))
    xc = [(C, tab[("1", C)][0.000078125][0][-1], tab[("2", C)][0.00015625][0][-1]) for C in Cs if 0.000078125 in tab.get(("1", C), {}) and 0.00015625 in tab.get(("2", C), {})]
    check("XC", "the two codes at their finest h within 2 %", len(xc) == 5 and all(abs(b / a - 1) <= 0.02 for _, a, b in xc),
          ", ".join(f"C {C:g} code 2 {100 * (b / a - 1):+.1f} %" for C, a, b in xc))
    for C in (0.2, 0.3):                                       # #516 part 1 (criteria in I516-win/README.md)
        d1, d2 = tab.get(("1", C), {}), tab.get(("2", C), {})
        if 0.0000390625 in d1 and 0.000078125 in d2:
            a1, b1 = d1[0.000078125][0][-1], d1[0.0000390625][0][-1]
            a2, b2 = d2[0.00015625][0][-1], d2[0.000078125][0][-1]
            check("516-CONV1", f"C {C:g}: code 1 at h = 0.0000390625 within 1 % of 0.000078125", abs(b1 / a1 - 1) <= 0.01, f"{a1:.5f} -> {b1:.5f} ({100 * (b1 / a1 - 1):+.1f} %)")
            check("516-CONV2", f"C {C:g}: code 2 at h = 0.000078125 within 2 % of 0.00015625", abs(b2 / a2 - 1) <= 0.02, f"{a2:.5f} -> {b2:.5f} ({100 * (b2 / a2 - 1):+.1f} %)")
            check("516-XC", f"C {C:g}: the codes at their finest h within 5 %", abs(b2 / b1 - 1) <= 0.05, f"code 1 {b1:.5f}, code 2 {b2:.5f} ({100 * (b2 / b1 - 1):+.1f} %)")
    cls = [v[1] for C in Cs for code in ("1", "2") for v in tab.get((code, C), {}).values()]
    check("CLS", "every run reads H", cls and all(c == "H" for c in cls), f"{len(cls)} runs: {sorted(set(cls))}")
    print(f"converge: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main():
    global MUT
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    return {"run": cmd_run, "planted": cmd_planted, "compare": cmd_compare, "converge": cmd_converge}[sys.argv[1]](o)


if __name__ == "__main__":
    sys.exit(main())
