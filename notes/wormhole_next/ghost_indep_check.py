#!/usr/bin/env python3
"""Checks K1, K2, K2b, K4, K5, K6, K9 of issue #365 (bars in negative-mass-raw I365-mac/README.md, section 4).

    python3 ghost_indep_check.py --check K1,K2,K4,K5,K6,K9 [--D 4] [--kf 63] [--mutate=NAME[=F]] [--out FILE]

Each check prints its numbers, the bar and a verdict.  Exit 0 when every requested check passes; with --mutate the
exit is 0 when at least one requested check fails ("fires") and 1 when none does.
Mutations: omega=F (background frequency scaled, K1), gap (last centre piece dropped, K1, K2b),
noh and signT (test-field equation, K2, K2b, K4, K9),
lscale=F (ell term scaled, K6), pf=F (planted factor mu + F instead of mu + 0.17, K5), pshift=F (K9 pole centre moved).
K3 (symbolic) is ghost_indep_sym.py.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ghost_indep as gi  # noqa: E402

CLD = os.path.expanduser("~/Source/choptuik-large-d")
STATES = {
    4.0: CLD + "/hp/data/lowD_states/lowDn_D4.0000_M64.npz",
    5.0: os.path.expanduser("~/Source/negative-mass-i350-cld/states/down_D5.0000.npz"),
    6.0: os.path.expanduser("~/Source/negative-mass-i350-cld/states/down_D6.0000.npz"),
    10.0: CLD + "/hp/data/states/up_D10.0000.npz",
}
MU0 = {4.0: -0.3651202372, 5.0: -0.4430361582, 6.0: -0.5052240827, 10.0: -0.6761242034}
OMEGA_D4 = 1.8236169217553693

RESULTS = []


def report(cid, what, value, bar, ok, note=""):
    RESULTS.append(dict(id=cid, what=what, value=value, bar=bar, ok=bool(ok), note=note))
    print("%-4s %-58s %-12s bar %-9s %s %s" % (cid, what, "%.3e" % value if isinstance(value, float) else value,
                                                bar, "pass" if ok else "FAIL", note), flush=True)


def parse_mut(items):
    out = {}
    for it in items or []:
        k, _, v = it.partition("=")
        out[k] = float(v) if v else True
    return out


# ---------------------------------------------------------------------------------------------
def check_k1(path, mut):
    bg = gi.Background(path, mutate={k: v for k, v in mut.items() if k in ("omega", "gap")})
    nd, M, nodes = bg.st["nd"], bg.M, bg.nodes
    S = bg.centre_series(40)
    pw = nodes[0] ** np.arange(41)
    e = [np.abs(pw @ S[f] - nd[0][j]).max() for j, f in enumerate("pmac")]
    report("K1", "centre series vs node 0 (p, m, a, c: max)", float(max(e)), "1e-13", max(e) <= 1e-13,
           "p %.1e m %.1e a %.1e c %.1e" % tuple(e))
    ac, cc = bg.ac(nodes[0], ('cs',))
    e = max(np.abs(ac - nd[0][2]).max(), np.abs(cc - nd[0][3]).max())
    report("K1", "centre piece as the integrators use it (Kc terms) at node 0, a and c", float(e), "1e-13", e <= 1e-13)
    pcs = bg.pieces()
    gaps = [abs(pcs[i + 1][0] - pcs[i][1]) for i in range(len(pcs) - 1)]
    ends = max(pcs[0][0] - 1e-8, 1.0 - pcs[-1][1], 0.0)
    gmax = max(gaps + [ends])
    report("K1", "pieces cover [1e-8, 1] without a gap (largest gap)", float(gmax), "1e-14", gmax <= 1e-14,
           "%d pieces, first node %.3g" % (len(pcs), nodes[0]))
    H = bg.horizon_series(bg.Kh)
    pw = (1.0 - nodes[-1]) ** np.arange(bg.Kh + 1)
    e = [np.abs(pw @ H[f] - nd[-1][j]).max() for j, f in enumerate("pmac")]
    report("K1", "light-cone series vs last node (p, m, a, c: max)", float(max(e)), "1e-12", max(e) <= 1e-12,
           "p %.1e m %.1e a %.1e c %.1e" % tuple(e))
    eac = epm = 0.0
    for i in range(len(nodes) - 1):
        sol = solve_ivp(bg.rhs, (nodes[i], nodes[i + 1]), nd[i].reshape(-1), method="DOP853", rtol=1e-13, atol=1e-15)
        Y = sol.y[:, -1].reshape(4, M)
        epm = max(epm, np.abs(Y[0] - nd[i + 1][0]).max(), np.abs(Y[1] - nd[i + 1][1]).max())
        eac = max(eac, np.abs(Y[2] - nd[i + 1][2]).max(), np.abs(Y[3] - nd[i + 1][3]).max())
    report("K1", "node-to-node integration, a and c", float(eac), "1e-11", eac <= 1e-11)
    report("K1", "node-to-node integration, p and m", float(epm), "1e-9", epm <= 1e-9)


def check_k2(path, mut, kf):
    bg = gi.Background(path)
    G = gi.Ghost(bg, 0, kf=kf, mutate={k: v for k, v in mut.items() if k in ("noh", "signT")})
    Q, r, M, nodes, nd = G.Q, G.r, bg.M, bg.nodes, bg.st["nd"]
    om = bg.omega
    kk = np.fft.fftfreq(2 * M, d=1.0 / (2 * M))

    def inv_dtau(f):
        """psi with omega d_theta psi = f, f odd: spectral division on the antiperiodic extension (no linear solve)."""
        F = np.fft.fft(np.concatenate([f, -f]))
        out = np.zeros_like(F)
        nz = np.abs(kk) > 0.5
        out[nz] = F[nz] / (1j * om * kk[nz])
        return np.fft.ifft(out).real[:M]
    worst, wi = 0.0, None
    for i, x in enumerate(nodes):
        p, m, a, c = nd[i]
        dp, dm, da, dc = bg.rhs(x, nd[i].reshape(-1)).reshape(4, M)
        tau_t = c * (p - m) / x - (p + m)
        dtau_t = (dc * (p - m) + c * (dp - dm)) / x - c * (p - m) / x ** 2 - (dp + dm)
        psi = inv_dtau(tau_t)
        dpsi = inv_dtau(dtau_t)
        piece = ('ch', i) if i < len(nodes) - 1 else ('hs',)
        f = G.make_rhs(0.0, piece)
        Y = np.zeros((2 * r, r))
        Y[:r, 0] = Q.T @ psi
        Y[r:, 0] = Q.T @ (p + m)
        out = f(x, Y.ravel()).reshape(2 * r, r)[:, 0]
        tgt = np.concatenate([Q.T @ dpsi, Q.T @ (dp + dm)])
        res = max(np.abs(out[:r] - tgt[:r]).max() / max(np.abs(tgt[:r]).max(), np.abs(out[:r]).max()),
                  np.abs(out[r:] - tgt[r:]).max() / max(np.abs(tgt[r:]).max(), np.abs(out[r:]).max()))
        if res > worst:
            worst, wi = res, i
    report("K2", "boost solves the (psi, s) system at l = 0, mu = 0, all nodes", float(worst), "1e-11", worst <= 1e-11,
           "worst node %d (x = %.2f)" % (wi, nodes[wi]))


def check_k2b(path, mut, kf, xm=0.5, u0=0.1, K=40, x0=1e-6):
    """The exact boost (the background scalar at mu = 0, l = 0) lies in both matching spans at x_m: relative distance of
    its (psi, s) vector from span(Y_c) and from span(Y_h), the columns the solver integrates from x0 and from 1 - u0."""
    bg = gi.Background(path, mutate={k: v for k, v in mut.items() if k == "gap"})
    G = gi.Ghost(bg, 0, kf=kf, mutate={k: v for k, v in mut.items() if k in ("noh", "signT")})
    M, om, nodes, nd = bg.M, bg.omega, bg.nodes, bg.st["nd"]
    kk = np.fft.fftfreq(2 * M, d=1.0 / (2 * M))

    def inv_dtau(f):
        F = np.fft.fft(np.concatenate([f, -f]))
        out = np.zeros_like(F)
        nz = np.abs(kk) > 0.5
        out[nz] = F[nz] / (1j * om * kk[nz])
        return np.fft.ifft(out).real[:M]
    i = int(np.argmin(np.abs(nodes - xm)))
    x = nodes[i]
    p, m, a, c = nd[i]
    v = np.concatenate([G.Q.T @ inv_dtau(c * (p - m) / x - (p + m)), G.Q.T @ (p + m)])
    Yc, _ = G.propagate(G.centre_start(0.0), 0.0, x0, x)
    Yh0, _, tail = G.horizon_start(0.0, u0, K)
    Yh0, _ = np.linalg.qr(Yh0)
    Yh, _ = G.propagate(Yh0, 0.0, 1.0 - u0, x)

    def dist(Y):
        Qm, _ = np.linalg.qr(Y)
        return float(np.linalg.norm(v - Qm @ (Qm.T @ v)) / np.linalg.norm(v))
    dc, dh = dist(Yc), dist(Yh)
    worst = max(dc, dh)
    report("K2b", "boost lies in span(Y_c) and span(Y_h) at x = %.2f (max relative distance)" % x, worst, "1e-10", worst <= 1e-10,
           "centre %.1e horizon %.1e (horizon tail %.0e)" % (dc, dh, tail))


# ---------------------------------------------------------------------------------------------
def real_zeros(G, lo, hi, step, kw, label=""):
    """Sign changes of the signed smallest singular value on [lo, hi] (grid step), Brent-refined.  Returns a list of
    (root, |sigma| at root, kind) with kind 'zero' or 'pole' (a sign flip with |sigma| not small)."""
    f = lambda mu: G.signed_sigma(mu, **kw)
    grid = np.arange(lo, hi + 1e-12, step)
    vals = [f(mu) for mu in grid]
    out = []
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] < 0:
            z = brentq(f, grid[i], grid[i + 1], xtol=1e-14, rtol=1e-14)
            s = abs(f(z))
            out.append((z, s, "zero" if s < 1e-9 else "pole"))
    return out


def check_k4(D, kf, mut, kw, box=True, cache=None):
    path = STATES[D]
    bg = gi.Background(path)
    G = gi.Ghost(bg, 0, kf=kf, mutate={k: v for k, v in mut.items() if k in ("noh", "signT")})
    mu0 = MU0[D]
    zs = real_zeros(G, mu0 - 0.1, 0.1, 0.05, kw)
    for z, s, kind in zs:
        print("     real sign change %.12f  |sigma| %.1e  %s" % (z, s, kind), flush=True)
    zz = [z for z, s, kind in zs if kind == "zero"]
    d = min([abs(z - mu0) for z in zz], default=np.inf)
    report("K4", "l = 0, D = %g, kf = %d: real zero against section 1.3 mu_0" % (D, kf), float(d), "1e-8", d <= 1e-8,
           "zero %.12f" % min(zz, key=lambda z: abs(z - mu0)) if zz else "no zero found")
    db = min([abs(z) for z in zz], default=np.inf)
    report("K4", "l = 0 boost zero at mu = 0 (reported)", float(db), "1e-8", db <= 1e-8)
    if not box:
        return None
    om = bg.omega
    ev = gi.Evaluator(G, **kw)
    if cache is not None:
        cache["ev"] = ev
    W, wf = gi.count_rect(ev, mu0 - 0.08, 0.08, -om / 2, om / 2)
    pl = G.poles_in(mu0 - 0.08, 0.08, -om / 2, om / 2)
    report("K4", "l = 0 count in B0 = (mu_0 - 0.08, 0.08) x (-w/2, w/2), zeros", int(W + len(pl)), "2",
           W + len(pl) == 2, "winding %.3f, poles inside %d" % (wf, len(pl)))
    return ev


def check_k5(D, kf, mut, kw, ev):
    bg_om = ev.G.bg.omega
    mu0 = MU0[D]
    pf = mut.get("pf", 0.17)

    class Planted(gi.Evaluator):
        def __init__(self):
            self.__dict__.update(ev.__dict__)
            self.cache = ev.cache

        def ld(self, mu):
            return ev.raw(mu) + np.log(complex(mu) + pf) - self.gshift * complex(mu)
    pe = Planted()
    zs, bad = gi.find_zeros(pe, mu0 - 0.08, 0.08, -bg_om / 2, bg_om / 2, poles=ev.G.poles_in(mu0 - 0.08, 0.08, -bg_om / 2, bg_om / 2),
                            verbose=False)
    zr = sorted([z for z, *_ in zs], key=lambda z: z.real)
    print("     planted run zeros: %s ; unresolved %s" % ([("%.10f" % z.real, "%+.1e" % z.imag) for z in zr], bad), flush=True)
    d = min([abs(z - (-0.17)) for z in zr], default=np.inf)
    report("K5", "planted zero (mu + 0.17) through the same finder", float(d), "1e-9", d <= 1e-9,
           "found %d zeros, unresolved cells %d" % (len(zr), len(bad)))
    dm = min([abs(z - mu0) for z in zr], default=np.inf)
    report("K5", "mu_0 recovered in the same planted run", float(dm), "1e-8", dm <= 1e-8)


def k6_box(ell, om):
    """Search box of K6 (amendment A2): the section 4a box shifted by (+0.175, -0.125) so that no planted zero or pole lies
    within 0.025 of a quadtree split line (Im = w was the first split line of the original box)."""
    return (-ell - 2.5 + 0.175, 0.1 + 0.175, om - 0.3 - 0.125, om + 0.3 - 0.125)


def check_k6(kf, mut, kw, ells=(1, 2, 3), Df=5.0):
    om = OMEGA_D4
    bg = gi.Background(flat=True, D=Df, M=64, omega=om)
    for ell in ells:
        G = gi.Ghost(bg, ell, kf=kf, mutate={k: v for k, v in mut.items() if k == "lscale"})
        ev = gi.Evaluator(G, **kw)
        box = k6_box(ell, om)
        pl = G.poles_in(*box)
        zs, bad = gi.find_zeros(ev, *box, poles=[m for k, m in pl], verbose=False, min_size=0.2)
        zr = sorted([z for z, *_ in zs], key=lambda z: -z.real)
        want = [complex(-ell - j, om) for j in range(3)]
        errs = [min([abs(z - w) for z in zr], default=np.inf) for w in want]
        report("K6", "flat D = %g, l = %d: zeros at -d + i w, d = l, l+1, l+2 (max error)" % (Df, ell), float(max(errs)),
               "1e-9", max(errs) <= 1e-9, "found %d, unresolved %d, poles in box %d" % (len(zr), len(bad), len(pl)))


def check_k9(kf, mut, kw, Df=5.0):
    om = OMEGA_D4
    bg = gi.Background(flat=True, D=Df, M=64, omega=om)
    G = gi.Ghost(bg, 1, kf=kf, mutate={k: v for k, v in mut.items() if k in ("noh", "signT")})
    ev = gi.Evaluator(G, **kw)
    P = sorted(G.poles_in(-3.0, 0.1, 0.5 * om, 1.5 * om, kmax=6), key=lambda t: -t[1].real)
    shift = mut.get("pshift", 0.0)
    ok = True
    worst = 0.0
    for k, m in P[:3]:
        c = m + shift
        # square of half-side 0.1 around the predicted pole
        W, wf = gi.count_rect(ev, c.real - 0.1, c.real + 0.1, c.imag - 0.1, c.imag + 0.1)
        worst = max(worst, abs(wf + 1.0))
        ok &= (W == -1)
    report("K9", "flat l = 1: winding -1 around each computed horizon pole (3 poles, max |w + 1|)", float(worst), "0.05",
           ok and worst <= 0.05)


# ---------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", default="K1,K2,K4,K5,K6,K9")
    ap.add_argument("--D", type=float, default=4.0)
    ap.add_argument("--kf", type=int, default=63)
    ap.add_argument("--xm", type=float, default=0.5)
    ap.add_argument("--u0", type=float, default=0.1)
    ap.add_argument("--K", type=int, default=40)
    ap.add_argument("--mutate", action="append")
    ap.add_argument("--no-box", dest="no_box", action="store_true", help="K4: skip the B0 count (controls at other D)")
    ap.add_argument("--ells", default="1,2,3", help="K6: which l to run")
    ap.add_argument("--out")
    ap.add_argument("--evlog", help="append every evaluation (jsonl) to this file")
    ap.add_argument("--preload", action="append", default=[], help="jsonl of earlier evaluations to reuse")
    a = ap.parse_args()
    gi.EVLOG = a.evlog
    gi.PRELOAD = a.preload
    mut = parse_mut(a.mutate)
    kw = dict(xm=a.xm, u0=a.u0, K=a.K)
    todo = a.check.split(",")
    t0 = time.time()
    print("ghost_indep_check: D %g kf %d %s mutate %s" % (a.D, a.kf, kw, mut), flush=True)
    ev = None
    if "K1" in todo:
        check_k1(STATES[a.D], mut)
    if "K2" in todo:
        check_k2(STATES[a.D], mut, a.kf)
    if "K2b" in todo:
        check_k2b(STATES[a.D], mut, a.kf, xm=a.xm, u0=a.u0, K=a.K)
    if "K4" in todo or "K5" in todo:
        ev = check_k4(a.D, a.kf, mut, kw, box=not a.no_box)
    if "K5" in todo and ev is not None:
        check_k5(a.D, a.kf, mut, kw, ev)
    if "K6" in todo:
        check_k6(a.kf, mut, kw, ells=tuple(int(t) for t in a.ells.split(',')))
    if "K9" in todo:
        check_k9(a.kf, mut, kw)
    bad = [r for r in RESULTS if not r["ok"]]
    print("done in %.0f s: %d checks, %d fail" % (time.time() - t0, len(RESULTS), len(bad)), flush=True)
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(dict(args=vars(a), results=RESULTS), fh, indent=1)
    if mut:
        print("mutation %s: %s" % (mut, "FIRES" if bad else "DOES NOT FIRE"))
        sys.exit(0 if bad else 1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
