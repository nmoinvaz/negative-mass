#!/usr/bin/env python3
"""Box-free s_min(v) of the Alcubierre Witten operator to 40 v_c, per J_z sector, with a certificate for every v (#97).

    python3 zero_modes_sectors.py planted [--mutate=NAME]
    python3 zero_modes_sectors.py scan --sigma=2 --m=0.5 --sign=-1 --out=FILE.json [--to=40] [--at=40,70] [--rout=800] [--nth=24]
                                                                   the certified scan of one sector and sign
    python3 zero_modes_sectors.py report --raw=DIR [--mutate=NAME]                               the checks declared in the raw README
    python3 zero_modes_sectors.py report526 --raw=RAWROOT [--mutate=swap_m|res_off]              #526: sectors 7/2, 9/2 and m = 1/2 to 100 v_c
    python3 zero_modes_sectors.py qep --sigma=2 --m=0.5 --out=FILE.json [--mu=1e-6]            the quadratic-problem certificate (small n only)

s_min(v) = inf ||(S - v M) psi|| / ||S psi|| over psi in H^1-dot, S = sigma.grad, M = tau/2, tau = -f'(r) cos(theta), f the tanh warp
profile at sigma R = 2 or 4 (R = 1), as #69 and the coordinator's check69.py (#69's closing comment), whose assembly this reuses: per sector
J_z = m, psi = (A e^{i(m-1/2)phi}, B e^{i(m+1/2)phi}) on cubic B-splines in (r, theta), the residual exact on the subspace. With K the
||S psi||^2 matrix and C, Gt the whitened cross and M^2 matrices, s_min(v)^2 = lambda_min(Q(v)), Q(v) = I - v (C + C^T) + v^2 Gt for real v.
Each value bounds the continuum s_min from above (a minimum over a subspace).

The scan's certificate (#97's, on the subspace): for any psi, ||(S - v' M) psi|| >= ||(S - v M) psi|| - |v' - v| ||M psi|| and
||M psi|| <= L ||S psi|| with L = sqrt(lambda_max(Gt)), so s_min(v') >= s_min(v) - L |v' - v|. From each sample v_k the next is
v_k + (s_min(v_k) - TARGET) / L: every v between them has s_min > TARGET = 1e-3. s_min at a sample is the least eigenvalue of Q(v) by
Lanczos (random start, three eigenvalues), checked against the dense solver at every 20th sample and at the scan's minimum.

The quadratic-problem certificate (on the subspace, for every v at once; O(n^3) in 2n, so small n only): lambda_min(Q(v)) is continuous
in v and equals 1 at v = 0, so it can reach mu only
at a real root v of det(v^2 Gt - v (C + C^T) + (1 - mu) I) = 0. The roots are the eigenvalues of the 2n x 2n companion pencil
[[0, I], [-(1 - mu) I, C + C^T]] - v [[I, 0], [0, Gt]]. No real root in [-V, V] means s_min(v) > sqrt(mu) for all |v| <= V. A candidate
root with a small imaginary part is checked by evaluating s_min at its real part.

Mutations: `half` (tau doubled; the comparison with check69's values fails), `gdrop` (the projected residual for the exact one; values
move), `lip` (the scan's L shrunk 20-fold: the steps grow and a measured slope exceeds the claimed L, so LIP fails), `mu_high` (the
quadratic certificate's level raised to s = 0.3).
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.interpolate import BSpline

K4, NG = 3, 6
S_SOB = 3 * (np.pi / 2) ** (4 / 3)
MUT = None
CHECK69 = {  # check69.py's box-free values (#69 review): min over m = 1/2, 3/2, 5/2 and sign, at v/v_c = 1, 4, 10
    2.0: {1: 0.6568, 4: 0.3476, 10: 0.2217}, 4.0: {1: 0.6825, 4: 0.3773, 10: 0.2527}}


def knots_r(h, rcore, q, rout):
    br = list(np.arange(0.0, rcore + 1e-12, h))
    d = h
    while br[-1] < rout:
        d *= q
        br.append(min(br[-1] + d, rout) if rout - br[-1] - d > 0.3 * d else rout)
    return np.array(br)


def basis1d(br):
    t = np.r_[[br[0]] * K4, br, [br[-1]] * K4]
    n = len(t) - K4 - 1
    g, w = np.polynomial.legendre.leggauss(NG)
    a, b = br[:-1, None], br[1:, None]
    x = (0.5 * (b - a) * g + 0.5 * (a + b)).ravel()
    wx = (0.5 * (b - a) * w).ravel()
    V = np.zeros((len(x), n))
    dV = np.zeros((len(x), n))
    for j in range(n):
        c = np.zeros(n)
        c[j] = 1.0
        s = BSpline(t, c, K4)
        V[:, j] = s(x)
        dV[:, j] = s.derivative()(x)
    return x, wx, V, dV


def assemble(tau_fn, m, br, nth):
    """Whitened matrices C = L^-1 N L^-T and Gt = L^-1 G L^-T, K = L L^T (check69.py's assembly)."""
    r, wr, Nr, dNr = basis1d(br)
    th, wt, Tt, dTt = basis1d(np.linspace(0.0, np.pi, nth + 1))
    R, TH = np.meshgrid(r, th, indexing="ij")
    R, TH = R.ravel(), TH.ravel()
    W = np.outer(wr * r ** 2, wt * np.sin(th)).ravel()
    c, s = np.cos(TH), np.sin(TH)
    rho = R * s
    kr, kt = Nr.shape[1], Tt.shape[1]
    keep_r = np.arange(kr - 1)
    axis0 = np.arange(1, kt - 1)
    kA = np.arange(kt) if m == 0.5 else axis0
    out = {}
    for name, kt_ in (("A", kA), ("B", axis0)):
        Nr_, dNr_ = sp.csr_matrix(Nr[:, keep_r]), sp.csr_matrix(dNr[:, keep_r])
        T_, dT_ = sp.csr_matrix(Tt[:, kt_]), sp.csr_matrix(dTt[:, kt_])
        F = sp.kron(Nr_, T_).tocsr()
        Fr = sp.kron(dNr_, T_).tocsr()
        Ft = sp.kron(Nr_, dT_).tocsr()
        out[name] = (F, sp.diags(c) @ Fr - sp.diags(s / R) @ Ft, sp.diags(s) @ Fr + sp.diags(c / R) @ Ft)
    FA, dzA, drA = out["A"]
    FB, dzB, drB = out["B"]
    S1 = sp.hstack([dzA, drB + sp.diags((m + 0.5) / rho) @ FB]).tocsr()
    S2 = sp.hstack([drA - sp.diags((m - 0.5) / rho) @ FA, -dzB]).tocsr()
    Mv = 0.5 * tau_fn(R, c)
    if MUT == "half":
        Mv = 2 * Mv
    F1 = sp.hstack([FA, sp.csr_matrix(FB.shape)]).tocsr()
    F2 = sp.hstack([sp.csr_matrix(FA.shape), FB]).tocsr()
    Wd = sp.diags(W)
    WM = sp.diags(W * Mv)
    WMM = sp.diags(W * Mv ** 2)
    K = (S1.T @ Wd @ S1 + S2.T @ Wd @ S2).toarray()
    N = (S1.T @ WM @ F1 + S2.T @ WM @ F2).toarray()
    G = (F1.T @ WMM @ F1 + F2.T @ WMM @ F2).toarray()
    if MUT == "gdrop":
        G = None
    L = sla.cholesky(K, lower=True)

    def wh(X):
        return sla.solve_triangular(L, sla.solve_triangular(L, X.T, lower=True).T, lower=True)
    C = wh(N)
    Gt = C.T @ C if G is None else wh(G)
    return C, 0.5 * (Gt + Gt.T)


def smin(C, Gt, v):
    Q = np.eye(C.shape[0]) - (v * C + np.conj(v) * C.T) + abs(v) ** 2 * Gt
    lam = sla.eigvalsh(0.5 * (Q + Q.conj().T), subset_by_index=[0, 0])[0]
    return float(np.sqrt(max(lam, 0.0)))


def qep_roots(C, Gt, mu):
    """Eigenvalues v of det(v^2 Gt - v A + (1 - mu) I) = 0, A = C + C^T, from the 2n companion pencil."""
    n = C.shape[0]
    A = C + C.T
    I = np.eye(n)
    Z = np.zeros((n, n))
    P0 = np.block([[Z, I], [-(1.0 - mu) * I, A]])
    P1 = np.block([[I, Z], [Z, Gt]])
    w = sla.eig(P0, P1, right=False, overwrite_a=True, overwrite_b=True, check_finite=False)
    return w[np.isfinite(w)]


def profile(sR):
    sig = float(sR)

    def fp(r):
        a, b = np.clip(sig * (r + 1), -350, 350), np.clip(sig * (r - 1), -350, 350)
        return sig * (1 / np.cosh(a) ** 2 - 1 / np.cosh(b) ** 2) / (2 * np.tanh(sig))
    g, w = np.polynomial.legendre.leggauss(400)
    rr = 15 * (g + 1) / 2
    ww = 15 * w / 2
    vc = 2 * np.sqrt(S_SOB) / (np.pi * np.sum(ww * rr ** 2 * np.abs(fp(rr)) ** 3)) ** (1 / 3)
    return fp, vc


def disc(o, sR):
    h = float(o.get("h", 0.1 if sR <= 2 else 0.05))
    return knots_r(h, float(o.get("rcore", 4.0)), float(o.get("q", 1.15)), float(o.get("rout", 800.0))), int(o.get("nth", 24))


TS = [0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 21, 25, 30, 35, 40]    # v / v_c, both signs


def cmd_samples(o):
    sR, m = float(o["sigma"]), float(o["m"])
    fp, vc = profile(sR)
    br, nth = disc(o, sR)
    t0 = time.time()
    C, Gt = assemble(lambda R, c: -fp(R) * c, m, br, nth)
    ta = time.time() - t0
    rows = []
    for t in TS:
        for sgn in (+1, -1):
            rows.append(dict(t=t, sign=sgn, smin=smin(C, Gt, sgn * t * vc)))
        print(f"  t {t:5g}: s(+v) {rows[-2]['smin']:.6f}  s(-v) {rows[-1]['smin']:.6f}", flush=True)
    L = float(np.sqrt(sla.eigvalsh(Gt, subset_by_index=[Gt.shape[0] - 1, Gt.shape[0] - 1])[0]))
    rec = dict(sigma=sR, m=m, vc=vc, n=int(C.shape[0]), h=float(br[1] - br[0]), nth=nth, rout=float(br[-1]), lip=L, rows=rows,
               secs_assemble=ta, secs=time.time() - t0, mutation=MUT)
    json.dump(rec, open(o["out"], "w"), indent=1)
    print(f"samples sigma {sR:g} m {m:g}: vc {vc:.6f}, n {C.shape[0]}, L {L:.4f}, min s {min(r['smin'] for r in rows):.6f}, {rec['secs']:.0f} s", flush=True)
    return 0


TARGET = 1e-3


def smin_lanczos(Q, rng):
    from scipy.sparse.linalg import eigsh
    w = eigsh(Q, k=3, which="SA", v0=rng.standard_normal(Q.shape[0]), tol=1e-12, maxiter=50000, return_eigenvectors=False)
    return float(np.sqrt(max(min(w), 0.0)))


def cmd_scan(o):
    sR, m, sgn = float(o["sigma"]), float(o["m"]), int(o["sign"])
    fp, vc = profile(sR)
    br, nth = disc(o, sR)
    t0 = time.time()
    C, Gt = assemble(lambda R, c: -fp(R) * c, m, br, nth)
    A = C + C.T
    n = C.shape[0]
    L = float(np.sqrt(sla.eigvalsh(Gt, subset_by_index=[n - 1, n - 1])[0]))
    Lc = L / 20 if MUT == "lip" else L
    V = float(o.get("to", 40.0)) * vc
    rng = np.random.default_rng(97)
    at = [float(x) for x in str(o.get("at", "")).split(",") if x]           # further speeds sampled exactly (v / v_c)
    extra = sorted(t * vc for t in {1.0, 4.0, 10.0, *at} if t * vc <= V)
    rows, v, k = [], 0.0, 0
    while True:
        Q = np.eye(n) - (sgn * v) * A + v * v * Gt
        s = smin_lanczos(Q, rng)
        dense = None
        if k % 20 == 0:
            dense = float(np.sqrt(max(sla.eigvalsh(Q, subset_by_index=[0, 0])[0], 0.0)))
        rows.append([v / vc, s, dense])
        k += 1
        if k % 25 == 0:
            print(f"  v/vc {v / vc:8.4f}  s {s:.6f}  samples {k}  ({time.time() - t0:.0f} s)", flush=True)
        if v >= V:
            break
        if s <= TARGET:
            break
        step = (s - TARGET) / Lc
        nxt = min(v + step, V)
        for e in extra:                                       # also sample check69's speeds exactly
            if v < e < nxt:
                nxt = e
        v = nxt
    j = int(np.argmin([r[1] for r in rows]))
    vmin = rows[j][0] * vc
    Q = np.eye(n) - (sgn * vmin) * A + vmin * vmin * Gt
    rows[j][2] = float(np.sqrt(max(sla.eigvalsh(Q, subset_by_index=[0, 0])[0], 0.0)))
    rec = dict(sigma=sR, m=m, sign=sgn, vc=vc, V=V, n=n, lip=L, lip_claimed=Lc, target=TARGET, rows=rows, reached=bool(rows[-1][0] * vc >= V - 1e-9),
               smin_min=float(rows[j][1]), t_at_min=float(rows[j][0]), secs=time.time() - t0, mutation=MUT,
               disc=dict(h=float(br[1] - br[0]), rout=float(br[-1]), nth=nth))
    json.dump(rec, open(o["out"], "w"))
    print(f"scan sigma {sR:g} m {m:g} sign {sgn:+d}: vc {vc:.6f}, n {n}, L {L:.4f}, {len(rows)} samples to v/vc {rows[-1][0]:.3f}, "
          f"reached {rec['reached']}, least s {rec['smin_min']:.6f} at v/vc {rec['t_at_min']:.3f}; {rec['secs']:.0f} s", flush=True)
    return 0 if rec["reached"] else 1


def cmd_qep(o):
    sR, m = float(o["sigma"]), float(o["m"])
    mu = float(o.get("mu", 1e-6))
    if MUT == "mu_high":
        mu = 0.3 ** 2
    fp, vc = profile(sR)
    br, nth = disc(o, sR)
    t0 = time.time()
    C, Gt = assemble(lambda R, c: -fp(R) * c, m, br, nth)
    V = 40.0 * vc
    w = qep_roots(C, Gt, mu)
    tq = time.time() - t0
    near = [complex(z) for z in w if abs(z.real) <= V * 1.05 and abs(z.imag) <= 0.05 * max(abs(z.real), 1.0)]
    cand = []
    for z in sorted(near, key=lambda z: abs(z.imag)):
        s = smin(C, Gt, z.real)
        cand.append(dict(re=z.real, im=z.imag, smin_at_re=s))
    real_in = [c for c in cand if abs(c["im"]) <= 1e-8 * max(abs(c["re"]), 1.0) and abs(c["re"]) <= V]
    rec = dict(sigma=sR, m=m, vc=vc, V=V, mu=mu, n=int(C.shape[0]), nroots=int(len(w)), candidates=cand, real_in_range=real_in,
               certified=bool(not real_in and all(c["smin_at_re"] > 2 * np.sqrt(mu) for c in cand)), secs=time.time() - t0, secs_qep=tq,
               mutation=MUT)
    json.dump(rec, open(o["out"], "w"), indent=1)
    print(f"qep sigma {sR:g} m {m:g}: n {C.shape[0]}, {len(w)} roots, {len(cand)} near the real axis in |v| <= 40 vc, real in range "
          f"{len(real_in)}, certified {rec['certified']} (s > {np.sqrt(mu):.0e}); {rec['secs']:.0f} s", flush=True)
    return 0


def cmd_planted(o):
    """tau = 6/(1 + r^2) has zero modes at v = +-i and none on the real axis (check69.py's planted check), and the certificate on it."""
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"  {cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}", flush=True)
    br = knots_r(float(o.get("h", 0.1)), 4.0, 1.15, float(o.get("rout", 800.0)))
    C, Gt = assemble(lambda R, c: 6.0 / (1.0 + R ** 2), 0.5, br, int(o.get("nth", 24)))
    si, smi = smin(C, Gt, 1j), smin(C, Gt, -1j)
    sr = [smin(C, Gt, v) for v in (0.5, 1.0, 2.0, 3.0, -1.0)]
    check("P1", "s_min(+-i) below 1e-3", max(si, smi) < 1e-3, f"{si:.1e}, {smi:.1e}")
    check("P2", "real-v s_min above 0.5", min(sr) > 0.5, f"{min(sr):.4f}")
    Cs, Gs = assemble(lambda R, c: 6.0 / (1.0 + R ** 2), 0.5, knots_r(0.2, 4.0, 1.15, 200.0), 12)     # the quadratic certificate, small n
    w = qep_roots(Cs, Gs, 1e-6)
    pm = [z for z in w if abs(abs(z) - 1) < 2e-2 and abs(z.real) < 2e-2]
    realw = [z for z in w if abs(z.imag) <= 1e-8 * max(abs(z.real), 1) and abs(z.real) <= 3]
    check("P3", "the certificate finds roots near +-i and no real root in [-3, 3]", len(pm) >= 2 and not realw,
          f"{len(pm)} roots within 2e-2 of +-i ({', '.join(f'{z:.4f}' for z in pm[:4])}), real in range {len(realw)}")
    print(f"planted: {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""), flush=True)
    return 0 if ok else 1


MARGIN = 0.05


def cmd_report(o):
    """The checks declared in the raw README over DIR/runs/scan_*.json (or --dir=mut for the mutation runs); exits 1 when one fails."""
    import glob
    sub = o.get("dir", "runs")
    to = float(o.get("to", 40.0))
    scans = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(o["raw"], sub, "scan_*.json")))]
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    print("sigma  m    sign  n      L       samples  reached  least s    at v/vc")
    for r in sorted(scans, key=lambda r: (r["sigma"], r["m"], r["sign"])):
        print(f"{r['sigma']:<6g} {r['m']:<4g} {r['sign']:+d}    {r['n']:<6d} {r['lip']:.4f}  {len(r['rows']):<8d} {str(r['reached']):<8} {r['smin_min']:.6f}   {r['t_at_min']:.3f}")
    bad = []
    for r in scans:
        rows = r["rows"]
        if not r["reached"] or rows[-1][0] < to - 1e-9:
            bad.append(f"sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: ends at v/vc {rows[-1][0]:.3f}")
        for (t0, s0, _), (t1, s1, _) in zip(rows[:-1], rows[1:]):
            if s0 <= r["target"] or (t1 - t0) * r["vc"] > (s0 - r["target"]) / r["lip_claimed"] * (1 + 1e-12) + 1e-12:
                bad.append(f"sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: step at v/vc {t0:.4f}")
                break
    check("CERT", f"every scan reaches {to:g} v_c and each step lies inside its certified cone (s_min > {TARGET:g} throughout)", not bad, "; ".join(bad) or f"all {len(scans)} scans")
    bad = []
    for r in scans:
        rows = r["rows"]
        sl = max(abs(s1 - s0) / ((t1 - t0) * r["vc"]) for (t0, s0, _), (t1, s1, _) in zip(rows[:-1], rows[1:]))
        if sl > r["lip_claimed"] * (1 + 1e-9):
            bad.append(f"sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: measured slope {sl:.4f} > claimed L {r['lip_claimed']:.4f}")
    check("LIP", "no measured slope between samples exceeds the claimed L", not bad, "; ".join(bad) or "all")
    diffs = [abs(row[1] - row[2]) for r in scans for row in r["rows"] if row[2] is not None]
    check("LZ", "Lanczos equals the dense solver within 1e-9 where both ran", diffs and max(diffs) <= 1e-9, f"{len(diffs)} samples, max diff {max(diffs) if diffs else float('nan'):.1e}")
    for sR, ref in CHECK69.items():
        got = {}
        for r in scans:
            if r["sigma"] != sR or r["m"] not in (0.5, 1.5, 2.5):
                continue
            for t, s_, _ in r["rows"]:
                for tt in ref:
                    if abs(t - tt) < 1e-9:
                        got[tt] = min(got.get(tt, 9.0), s_)
        if got:
            dev = {tt: got.get(tt, float("nan")) - ref[tt] for tt in ref}
            check("C69", f"sigma R {sR:g}: min over m = 1/2, 3/2, 5/2 and sign at v/vc = 1, 4, 10 equals check69's within 1e-3",
                  all(abs(d) <= 1e-3 for d in dev.values()), ", ".join(f"{tt}: {got.get(tt, float('nan')):.5f} vs {ref[tt]:.4f}" for tt in ref))
    for sR in sorted({r["sigma"] for r in scans}):
        ms = sorted({r["m"] for r in scans if r["sigma"] == sR})
        if len(ms) < 2:
            continue
        top = [r for r in scans if r["sigma"] == sR and r["m"] == ms[-1]]
        low = [r for r in scans if r["sigma"] == sR and r["m"] < ms[-1]]
        worst = 9.0
        for rt in top:
            for t, s_, _ in rt["rows"]:
                lows = [np.interp(t, [x[0] for x in rl["rows"]], [x[1] for x in rl["rows"]]) for rl in low if rl["sign"] == rt["sign"]]
                lows += [np.interp(t, [x[0] for x in rl["rows"]], [x[1] for x in rl["rows"]]) for rl in low if rl["sign"] != rt["sign"]]
                worst = min(worst, s_ - min(lows))
        check("SECT", f"sigma R {sR:g}: the top sector m = {ms[-1]:g} exceeds the lower sectors' least s_min by {MARGIN:g} at every sampled v",
              worst >= MARGIN, f"least margin {worst:.4f}")
        # post hoc, not gated: s_min = 1 in every sector at v = 0, so the declared SECT cannot hold there
        worst1, tw, order = 9.0, None, []
        for rt in top:
            for t, s_, _ in rt["rows"]:
                if t < 1:
                    continue
                lows = [np.interp(t, [x[0] for x in rl["rows"]], [x[1] for x in rl["rows"]]) for rl in low]
                if s_ - min(lows) < worst1:
                    worst1, tw = s_ - min(lows), t
        for r in scans:
            if r["sigma"] != sR:
                continue
            for rl in scans:
                if rl["sigma"] != sR or rl["sign"] != r["sign"] or rl["m"] >= r["m"]:
                    continue
                for t, s_, _ in r["rows"]:
                    if t > 0 and s_ <= np.interp(t, [x[0] for x in rl["rows"]], [x[1] for x in rl["rows"]]):
                        order.append(f"m {r['m']:g} {r['sign']:+d} at v/vc {t:.3f}")
                        break
        print(f"SECT-POST (post hoc, not gated): sigma R {sR:g}: least margin of m = {ms[-1]:g} over sampled v >= v_c {worst1:.4f} "
              f"at v/vc {tw:.3f}; s_min rises with m at every sampled v > 0 in each sign: {'yes' if not order else 'no, ' + '; '.join(order)}")
    print("s_min at v/vc = 1, 4, 10 (sampled) and 40 (last sample):")
    for r in sorted(scans, key=lambda r: (r["sigma"], r["m"], r["sign"])):
        at = {round(t, 9): s_ for t, s_, _ in r["rows"]}
        print(f"  sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: " + "  ".join(f"{t:g}: {at.get(t, float('nan')):.6f}" for t in (1, 4, 10))
              + f"  {r['rows'][-1][0]:g}: {r['rows'][-1][1]:.6f}")
    if scans:
        g = min(scans, key=lambda r: r["smin_min"])
        print(f"MIN (reported): least s_min {g['smin_min']:.6f} at sigma R {g['sigma']:g}, m {g['m']:g}, sign {g['sign']:+d}, v/vc {g['t_at_min']:.3f}")
    print(f"report: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_points(o):
    """s_min at fixed speeds (no certificate) for one discretization: #536's θ ladder. --at=v/vc list; --nth, --h as disc()."""
    sR, m, sgn = float(o["sigma"]), float(o["m"]), int(o["sign"])
    fp, vc = profile(sR)
    br, nth = disc(o, sR)
    t0 = time.time()
    C, Gt = assemble(lambda R, c: -fp(R) * c, m, br, nth)
    A, n = C + C.T, C.shape[0]
    rng = np.random.default_rng(536)
    rows = []
    for t in [float(x) for x in str(o["at"]).split(",")]:
        v = sgn * t * vc
        Q = np.eye(n) - v * A + v * v * Gt
        s = smin_lanczos(Q, rng)
        if MUT == "offset":
            s += 1e-8
        d = float(np.sqrt(max(sla.eigvalsh(Q, subset_by_index=[0, 0])[0], 0.0))) if n <= 7000 else None
        rows.append([t, s, d])
        print(f"  v/vc {t:g}  s {s:.12f}" + (f"  dense {d:.12f}" if d is not None else "") + f"  ({time.time() - t0:.0f} s)", flush=True)
    rec = dict(sigma=sR, m=m, sign=sgn, vc=vc, n=n, nth=nth, h=float(br[1] - br[0]), rout=float(br[-1]), rows=rows, mutation=MUT,
               secs=time.time() - t0)
    json.dump(rec, open(o["out"], "w"))
    print(f"points sigma {sR:g} m {m:g} sign {sgn:+d} nth {nth} h {rec['h']:g}: n {n}, {len(rows)} speeds; {rec['secs']:.0f} s", flush=True)
    return 0


def cmd_report536(o):
    """#536's checks (declared in I536-win/README.md) over RAW/I536-win/points/*.json, with RAW/I526-win for the cross-checks."""
    import glob
    root = o["raw"]
    pts = {}
    folders = ["I536-win"] + [x for x in str(o.get("also", "")).split(",") if x]      # --also=I537-win: more rungs (#537)
    for f in sorted(glob.glob(os.path.join(root, "*", "points", "p_*.json"))):
        if f.split(os.sep)[-3] not in folders:
            continue
        r = json.load(open(f))
        pts[(r["sigma"], r["m"], r["sign"], r["nth"], r.get("mutation"))] = {round(t, 9): (s_, d) for t, s_, d in r["rows"]}
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    print(f"folders: {', '.join(folders)}")
    print("sigma  m    sign  nth  " + "  ".join(f"{t:>10g}" for t in (20, 40, 70, 100)))
    for k in sorted(k for k in pts if k[4] is None):
        print(f"{k[0]:<6g} {k[1]:<4g} {k[2]:+d}    {k[3]:<4d} " + "  ".join(f"{pts[k][t][0]:10.6f}" if t in pts[k] else " " * 10 for t in (20.0, 40.0, 70.0, 100.0)))
    diffs = [abs(s_ - d) for k, p in pts.items() if k[4] is None for s_, d in p.values() if d is not None]
    check("LZ", "Lanczos equals the dense solver within 1e-9 where both ran", diffs and max(diffs) <= 1e-9,
          f"{len(diffs)} points, max diff {max(diffs) if diffs else float('nan'):.1e}")

    def scan526(sub, sR):
        r = json.load(open(os.path.join(root, "I526-win", sub, f"scan_s{sR:g}_m0.5_e-1.json")))
        return {round(t, 9): s_ for t, s_, _ in r["rows"]}
    bad, n = [], 0
    for (sR, nth, sub) in ((2.0, 24, "runs100"), (2.0, 32, "res_nth"), (4.0, 24, "runs100")):
        ref, p = scan526(sub, sR), pts.get((sR, 0.5, -1, nth, None), {})
        for t in (40.0, 70.0, 100.0):
            n += 1
            if t not in p or abs(p[t][0] - ref[t]) > 1e-9:
                bad.append(f"sigma {sR:g} nth {nth} at {t:g}: {p[t][0] if t in p else float('nan'):.12f} vs {ref[t]:.12f}")
    check("X", "the nth 24 and 32 points equal #526's scan samples within 1e-9 at 40, 70, 100 v_c", not bad and n == 9, "; ".join(bad) or f"{n} points")
    mut = pts.get((2.0, 0.5, -1, 24, "offset"), {})
    ref = scan526("runs100", 2.0)
    check("XMUT", "the offset point (mutation) differs from #526 by more than 1e-9, as it must", 40.0 in mut and abs(mut[40.0][0] - ref[40.0]) > 1e-9,
          f"{abs(mut[40.0][0] - ref[40.0]) if 40.0 in mut else float('nan'):.1e}")
    print("CONV (declared reading): finest value, last step, previous step; converged = last step <= 1 % of s and smaller than the previous")
    for sR in (2.0, 4.0):
        ladder = sorted(k[3] for k in pts if k[:3] == (sR, 0.5, -1) and k[4] is None)
        for t in (20.0, 40.0, 70.0, 100.0):
            vals = [pts[(sR, 0.5, -1, nt, None)][t][0] for nt in ladder if t in pts[(sR, 0.5, -1, nt, None)]]
            if len(vals) < 3:
                print(f"  sigma {sR:g} v/vc {t:g}: fewer than 3 rungs")
                continue
            last, prev = abs(vals[-1] - vals[-2]), abs(vals[-2] - vals[-3])
            conv = last <= 0.01 * vals[-1] and last < prev
            print(f"  sigma {sR:g} v/vc {t:g}: nth {ladder[-1]} s {vals[-1]:.6f}, last step {last:.2e}, previous {prev:.2e}: {'converged' if conv else 'NOT converged'}")
    a, b = pts.get((2.0, 0.5, -1, 48, None), {}), pts.get((2.0, 1.5, -1, 48, None), {})
    marg = [b[t][0] - a[t][0] for t in (40.0, 100.0) if t in a and t in b]
    check("ORD48", "at nth 48, sigma R 2, -v: m = 3/2 exceeds m = 1/2 by 0.05 at 40 and 100 v_c", len(marg) == 2 and min(marg) >= 0.05,
          ", ".join(f"{x:.4f}" for x in marg))
    print(f"report536: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


RES_TOL = 0.01                                             # #526's declared relative bar between discretizations
RES_AT = (10.0, 40.0, 70.0, 100.0)


def cmd_report526(o):
    """#526's checks (declared in I526-win/README.md): RAW/I526-win/{runs7,runs100,res_rout,res_nth}, with RAW/I97-win/runs
    for m = 1/2 to 5/2. Mutations: `swap_m` relabels m = 1/2 as 9/2 (ORDER fails), `res_off` raises the finer scans by 2 % (RES fails)."""
    import glob
    root = o["raw"]

    def load(sub):
        return [json.load(open(f)) for f in sorted(glob.glob(os.path.join(root, sub, "scan_*.json")))]
    old, s7, s100, srout, snth = (load("I97-win/runs"), load("I526-win/runs7"), load("I526-win/runs100"),
                                  load("I526-win/res_rout"), load("I526-win/res_nth"))
    if MUT == "res_off":
        for r in srout + snth:
            r["rows"] = [[t, s_ * 1.02, d] for t, s_, d in r["rows"]]
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    new = s7 + s100 + srout + snth
    print("set       sigma  m    sign  n      L       samples  reached  to     least s    at v/vc")
    for name, rs in (("runs7", s7), ("runs100", s100), ("res_rout", srout), ("res_nth", snth)):
        for r in sorted(rs, key=lambda r: (r["sigma"], r["m"], r["sign"])):
            print(f"{name:<9} {r['sigma']:<6g} {r['m']:<4g} {r['sign']:+d}    {r['n']:<6d} {r['lip']:.4f}  {len(r['rows']):<8d} "
                  f"{str(r['reached']):<8} {r['V'] / r['vc']:<6g} {r['smin_min']:.6f}   {r['t_at_min']:.3f}")
    bad = []
    for r in new:
        rows = r["rows"]
        if not r["reached"] or abs(rows[-1][0] * r["vc"] - r["V"]) > 1e-9 * r["V"]:
            bad.append(f"sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: ends at v/vc {rows[-1][0]:.3f}")
        for (t0, s0, _), (t1, s1, _) in zip(rows[:-1], rows[1:]):
            if s0 <= r["target"] or (t1 - t0) * r["vc"] > (s0 - r["target"]) / r["lip_claimed"] * (1 + 1e-12) + 1e-12:
                bad.append(f"sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: step at v/vc {t0:.4f}")
                break
    check("CERT", f"each of the {len(new)} scans reaches its end and every step lies inside its certified cone (s_min > {TARGET:g})",
          len(new) == 16 and not bad, "; ".join(bad) or f"{len(new)} scans")
    bad = [f"sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}" for r in new
           if max(abs(s1 - s0) / ((t1 - t0) * r["vc"]) for (t0, s0, _), (t1, s1, _) in zip(r["rows"][:-1], r["rows"][1:])) > r["lip_claimed"] * (1 + 1e-9)]
    check("LIP", "no measured slope between samples exceeds the claimed L", not bad, "; ".join(bad) or "all")
    diffs = [abs(row[1] - row[2]) for r in new for row in r["rows"] if row[2] is not None]
    check("LZ", "Lanczos equals the dense solver within 1e-9 where both ran", diffs and max(diffs) <= 1e-9,
          f"{len(diffs)} samples, max diff {max(diffs) if diffs else float('nan'):.1e}")
    sect = [dict(r) for r in old + s7]
    if MUT == "swap_m":
        for r in sect:
            if r["m"] == 0.5:
                r["m"] = 4.5
            elif r["m"] == 4.5:
                r["m"] = 0.5

    def curve(r):
        return [x[0] for x in r["rows"]], [x[1] for x in r["rows"]]
    bad, marg = [], {}
    for sR in (2.0, 4.0):
        for sgn in (-1, 1):
            rs = sorted((r for r in sect if r["sigma"] == sR and r["sign"] == sgn), key=lambda r: r["m"])
            if [r["m"] for r in rs] != [0.5, 1.5, 2.5, 3.5, 4.5]:
                bad.append(f"sigma {sR:g} {sgn:+d}: sectors {[r['m'] for r in rs]}")
                continue
            ts = sorted({t for r in rs for t in curve(r)[0] if 1.0 <= t <= 40.0})
            for t in ts:
                vals = [float(np.interp(t, *curve(r))) for r in rs]
                if any(b <= a for a, b in zip(vals[:-1], vals[1:])):
                    bad.append(f"sigma {sR:g} {sgn:+d} at v/vc {t:.3f}")
                    break
                marg[(sR, sgn)] = min(marg.get((sR, sgn), 9.0), min(vals[3:]) - vals[0])
    check("ORDER", "s_min rises strictly with m = 1/2, 3/2, 5/2, 7/2, 9/2 at every sampled v in [v_c, 40 v_c], each sigma R and sign",
          not bad, "; ".join(bad) or "all four (sigma R, sign)")
    low = min(marg.values()) if marg else float("nan")
    check("MARG", "m = 7/2 and 9/2 exceed m = 1/2 of the same sign by 0.05 at every sampled v in [v_c, 40 v_c]", marg and low >= 0.05,
          ", ".join(f"sigma {k[0]:g} {k[1]:+d}: {v:.4f}" for k, v in sorted(marg.items())))
    o97 = {(r["sigma"], r["m"], r["sign"]): r for r in old}
    bad = []
    for r in s100:
        ref = o97.get((r["sigma"], r["m"], r["sign"]))
        at = {round(t, 9): s_ for t, s_, _ in r["rows"]}
        if ref is None or 40.0 not in at or abs(at[40.0] - ref["rows"][-1][1]) > 1e-9:
            bad.append(f"sigma {r['sigma']:g}: {at.get(40.0, float('nan')):.9f} against {ref['rows'][-1][1] if ref else float('nan'):.9f}")
    check("X40", "each 100 v_c scan's sample at 40 v_c equals #97's within 1e-9", len(s100) == 2 and not bad,
          "; ".join(bad) or f"{len(s100)} scans")
    base = {(r["sigma"], r["m"], r["sign"]): r for r in s100}
    lines, bad = [], []
    for name, rs in (("rout 1600", srout), ("nth 32", snth)):
        for r in rs:
            b = base.get((r["sigma"], r["m"], r["sign"]))
            atr = {round(t, 9): s_ for t, s_, _ in r["rows"]}
            atb = {round(t, 9): s_ for t, s_, _ in b["rows"]} if b else {}
            for t in [float(x) for x in str(o.get("res_at", "")).split(",") if x] or RES_AT:    # --res_at: dry runs only
                if t not in atr or t not in atb:
                    bad.append(f"{name}: no sample at {t:g}")
                    continue
                rel = atr[t] / atb[t] - 1
                lines.append(f"{name} sigma {r['sigma']:g} at {t:g}: {atr[t]:.6f} vs {atb[t]:.6f} ({rel:+.2e})")
                if abs(rel) > RES_TOL:
                    bad.append(f"{name} at {t:g}: {rel:+.2e}")
    check("RES", f"the rout 1600 and nth 32 scans equal the default within {RES_TOL:.0%} at v/vc = 10, 40, 70, 100",
          len(srout) == 1 and len(snth) == 1 and not bad, "; ".join(bad) or "all")
    for x in lines:
        print("  " + x)
    print("s_min at v/vc = 40, 70, 100 (runs100):")
    for r in s100:
        at = {round(t, 9): s_ for t, s_, _ in r["rows"]}
        print(f"  sigma {r['sigma']:g} m {r['m']:g} {r['sign']:+d}: " + "  ".join(f"{t:g}: {at.get(t, float('nan')):.6f}" for t in (40, 70, 100)))
    g = min(new, key=lambda r: r["smin_min"]) if new else None
    if g:
        print(f"MIN (reported): least s_min {g['smin_min']:.6f} at sigma R {g['sigma']:g}, m {g['m']:g}, sign {g['sign']:+d}, v/vc {g['t_at_min']:.3f}")
    print(f"report526: {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def main():
    global MUT
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    return {"planted": cmd_planted, "samples": cmd_samples, "qep": cmd_qep, "scan": cmd_scan, "report": cmd_report, "report526": cmd_report526, "points": cmd_points, "report536": cmd_report536}[sys.argv[1]](o)


if __name__ == "__main__":
    sys.exit(main())
