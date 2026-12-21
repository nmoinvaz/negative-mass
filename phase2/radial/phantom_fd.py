#!/usr/bin/env python3
"""Independent finite-difference spectrum (fd_check.fd_eigs, dense QZ) of the continued phantom stars.

    python phantom_fd.py SNAP_DIR MODES.jsonl OUT.json --alphas 1.5,2.0,3.0 [--ns 250,400,550] [--mutate=eps]
    python phantom_fd.py --selftest --snap SNAP_DIR
(the options of the update of 2026-12-21 are at the end of this text)

It shares with phantom_modes.py only the derived equations (radial_rhs_generated.py), not the method, as fd_check.py
does for the earlier stars. For each star:
  F1  the lowest FD real sigma^2 (the exact zero of the outer tail dropped), Richardson-extrapolated from the two largest
      n as a second-order scheme, agrees with the shooting root of MODES.jsonl to REL_TOL, and the FD values converge (the
      last change is smaller than the one before). The plain FD value at n = 550 is 4 to 5 percent off on these stars,
      because the dense QZ limits n and the wall is thin, so the plain difference is recorded and not judged. This criterion
      replaced "plain difference at most 3e-2 at n = 550" after the alpha_c = 1.5 selftest showed 3.9e-2 for a star whose
      root is known; it was fixed before the alpha_c = 3.0 run finished, and the plain-difference verdicts of the first
      run stay in fd.json as F1_plain.
  F2  there is no real FD eigenvalue below -1e-8 and no complex one with |sigma^2| < 0.3 and |Im| > 1e-7 at the
      smallest and the largest n (shooting sees only the real axis).
Exit 1 if one fails. --mutate=eps solves the FD problem for the canonical sign of the source (eps = +1) on the same
star, and F1 must fail. --selftest runs the alpha_c = 1.5 star, whose lowest root is the stored 1.2704e-2 of
strong_m.txt, once as it is and once with the mutation (F1 fires).

Update 2026-12-21 (#113): a grid mapped to the wall. The numbers above (fd.json of #10) are the old grid
r = r0 + (R - r0)(0.6 s^2 + 0.4 s), kept as --grid=old; their orders (1.44, 1.09) are below 2 because that grid has 9 to
18 points across the wall at n = 250..550. The default is now --grid=wall. With r_half where phi0 = phi_c/2 (phi_c =
phi0(r0)) and d = r(phi0 = 0.1 phi_c) - r(phi0 = 0.9 phi_c) the width of the wall, the points are r_i = C^-1(s_i C(R)) for
uniform s_i in [0, 1], where
    C(r) = int_{r0}^{r} [1 + A sech^2((x - r_half)/d)] dx,   A = WALL_AMP = 10 (--amp), d x --width-factor (default 1).
The spacing is h(r) ~ 1/(1 + A sech^2((r - r_half)/d)), 1/11 of the plain spacing at r_half. The map is analytic, so the box
scheme stays second order. F1 and F2 are unchanged. Two checks are added:
  F3  the plain FD value at the largest n is within PLAIN_TOL = 1e-2 of the shooting root (required at alpha_c = 2.0 and 3.0,
      recorded at the other stars; the distance to the crate value of #194 is recorded as well).
  F4  the order p fitted to the last three n (the fit of judge(), h ~ 1/n) is in [1.8, 2.2] (required at every star).
--mutate=eps must fire F1 and F3. --mutate=oldgrid solves on the old grid in the same code path and must fire F3 and F4.
--grid=old reproduces #10 (F1 and F2 only). --cache=FILE.jsonl keeps one line per (star, n, grid) and reuses it when the
run is repeated; a run with fewer than three n computes and gives no verdict. --table=OUT.json prints the tables of a run.
Result (numerical evidence; raw I113-rpi5, n = 250, 400, 550, 800, one thread; n = 1100 did not finish in 2 h): plain
error against shooting at n = 800 is 5.3e-4, 6.0e-4, 5.7e-4 at alpha_c = 1.5, 2.0, 3.0 (old grid at n = 550: 5.4e-2 at 2.0,
5.6e-2 at 3.0); the order from n = 400, 550, 800 is 2.002, 1.997, 2.009; F1 to F4 hold at all three stars; the Richardson
value with the fitted order is within 3.1e-7, 1.7e-6, 4.9e-6 of shooting. --mutate=eps fires F1 and F3 (49% and 59% off
at n = 550), --mutate=oldgrid reproduces #10 (orders 1.437, 1.092) and fires F3 and F4.
"""
import json
import os
import re
import sys
import warnings

warnings.filterwarnings("ignore")
import numpy as np  # noqa: E402
import scipy.linalg as sl  # noqa: E402

REL_TOL = 1e-2
NS = (250, 400, 550)
NS_WALL = (250, 400, 550, 800, 1100)
STORED_15 = 1.2704e-2
PLAIN_TOL = 1e-2
ORDER_BAND = (1.8, 2.2)
F3_STARS = (2.0, 3.0)
WALL_AMP = 10.0
CRATE = {2.0: 1.28430640508399647929969563322e-2, 3.0: 1.86850874779842754263187486000e-2}


def spectra(P, n, grid=None):
    """Lowest real FD roots (trivial zero dropped) and every finite eigenvalue of the dense pencil."""
    import fd_check as F
    cap = {}
    orig = sl.eig

    def grab(a, b, *args, **kw):
        cap["out"] = orig(a, b, *args, **kw)
        return cap["out"]
    sl.eig = grab
    try:
        real = F.fd_eigs(P, n, grid=grid)
    finally:
        sl.eig = orig
    allv = cap["out"][0]
    allv = allv[np.isfinite(allv)]
    real = real[np.abs(real) > 1e-8]
    return real, allv


def star_of(snap_dir, alpha, eps):
    import phantom_follow as F
    from radial_modes import RadialProblem
    g, ac = F.load_checkpoint(os.path.join(snap_dir, f"star_a{alpha:.4f}.npz"))
    st = F.solve_lapse(ac, F.EPS, g, g.R)
    P = RadialProblem(st)
    if eps != F.EPS:                       # the mutation, the canonical sign of the source on the same star
        P.eps = eps
    return P


def wall_geometry(P):
    """r_half (phi0 = phi_c/2), r90, r10 (phi0 = 0.9, 0.1 phi_c) and the width d = r10 - r90 of the wall, phi_c = phi0(r0)."""
    from scipy.optimize import brentq
    phic = P.st.bg(P.r0)[2]
    rr = np.linspace(P.r0, P.R, 8001)
    ph = P.st.bg(rr)[2]

    def at(f):
        i = int(np.argmax(ph < f * phic))
        return brentq(lambda x: P.st.bg(x)[2] - f * phic, rr[i - 1], rr[i], xtol=1e-13)
    r_half, r90, r10 = at(0.5), at(0.9), at(0.1)
    return dict(r_half=r_half, r90=r90, r10=r10, d=r10 - r90)


def wall_grid(rw, d, amp=WALL_AMP):
    """grid(P, n) for fd_check.fd_eigs: r_i = C^-1(s_i C(R)), s_i uniform on [0, 1], C' = 1 + amp sech^2((r - rw)/d)."""
    def grid(P, n):
        r0, R = P.r0, P.R

        def C(x):
            return (x - r0) + amp * d * (np.tanh((x - rw) / d) - np.tanh((r0 - rw) / d))
        t = np.linspace(0.0, 1.0, n) * C(R)
        lo, hi = r0 + t / (1.0 + amp), np.minimum(r0 + t, R)          # 1 <= C' <= 1 + amp brackets every root
        x = 0.5 * (lo + hi)
        for _ in range(200):
            f = C(x) - t
            lo, hi = np.where(f < 0, x, lo), np.where(f > 0, x, hi)
            xn = x - f / (1.0 + amp / np.cosh((x - rw) / d) ** 2)
            xn = np.where((xn <= lo) | (xn >= hi), 0.5 * (lo + hi), xn)
            done = np.max(np.abs(xn - x)) < 1e-14 * R
            x = xn
            if done:
                break
        x[0], x[-1] = r0, R
        return x
    return grid


def step_smoothness(r, d):
    """Largest |ln(h_{i+1}/h_i)| in units of h_max/d: at most 2 for the sech^2 map (|d ln C'/dr| <= 2/d), O(n) for a kink."""
    h = np.diff(r)
    return float(np.max(np.abs(np.diff(np.log(h)))) / (h.max() / d))


def grid_info(r, geom):
    h = np.diff(r)
    i = min(int(np.searchsorted(r, geom["r_half"])), len(h) - 1)
    return dict(h_half=float(h[i]), h_min=float(h.min()), h_max=float(h.max()),
                in_wall=int(np.sum((r >= geom["r90"]) & (r <= geom["r10"]))), step_smoothness=step_smoothness(r, geom["d"]))


def judge(fd, shoot, ns):
    """F1 from the FD values fd[n]: Richardson (order 2) on the two largest n against the shooting root, and convergence."""
    v = [fd[n] for n in ns]
    n1, n2 = ns[-2], ns[-1]
    extrap = (n2 ** 2 * v[-1] - n1 ** 2 * v[-2]) / (n2 ** 2 - n1 ** 2)
    rel = abs(extrap - shoot) / abs(shoot)
    conv = abs(v[-1] - v[-2]) < abs(v[-2] - v[-3])
    plain = {n: abs(fd[n] - shoot) / abs(shoot) for n in ns}
    info = dict(extrap=extrap, rel_extrap=rel, converging=conv, rel_plain=plain)
    try:                       # recorded, not judged: the order p of the three values and the extrapolation with it
        from scipy.optimize import brentq
        n0, v0 = ns[-3], v[-3]
        ratio = (v0 - v[-2]) / (v[-2] - v[-1])
        p = brentq(lambda q: (n0 ** -q - n1 ** -q) / (n1 ** -q - n2 ** -q) - ratio, 0.2, 6.0)
        ext_p = v[-1] - (v[-2] - v[-1]) * n2 ** -p / (n1 ** -p - n2 ** -p)
        info.update(order=p, extrap_fitted=ext_p, rel_extrap_fitted=(ext_p - shoot) / abs(shoot))
    except ValueError:
        pass
    return rel <= REL_TOL and conv, info


def verdicts(fd, shoot, ns):
    """F1 (judge) and the two checks of #113: F3, plain value at the largest n; F4, fitted order in ORDER_BAND."""
    ok1, d = judge(fd, shoot, ns)
    p = d.get("order")
    d["F3"] = d["rel_plain"][ns[-1]] <= PLAIN_TOL
    d["F4"] = p is not None and ORDER_BAND[0] <= p <= ORDER_BAND[1]
    return ok1, d


def cache_get(cache, key):
    if cache and os.path.exists(cache):
        for ln in open(cache):
            rec = json.loads(ln)
            if all(rec.get(k) == v for k, v in key.items()):
                return rec
    return None


def solve_n(P, alpha, n, kind, mutate, cache, amp, wfac):
    """The lowest real FD root and the finite spectrum's negative and complex parts at n, from the cache or computed."""
    wall = kind == "wall"
    key = dict(alpha_c=alpha, n=n, grid=kind, mutate=mutate, amp=amp if wall else None, wfac=wfac if wall else None)
    rec = cache_get(cache, key)
    if rec is not None:
        return rec
    import resource
    import time
    grid, info = None, {}
    if wall:
        geom = wall_geometry(P)
        grid = wall_grid(geom["r_half"], wfac * geom["d"], amp)
        info = dict(geom, **grid_info(grid(P, n), geom))
    t0 = time.time()
    real, allv = spectra(P, n, grid)
    cx = allv[(np.abs(allv) < 0.3) & (np.abs(allv.imag) > 1e-7)]
    rec = dict(key, lowest=float(real[0]) if len(real) else None, negative=[float(x) for x in real[real < -1e-8][:3]],
               complex=[complex(x).__repr__() for x in cx[:4]], n_finite=int(len(allv)), seconds=round(time.time() - t0, 1),
               rss_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2 if sys.platform == "darwin" else 1024.0), 1), grid_info=info)
    if cache:
        with open(cache, "a") as f:
            f.write(json.dumps(rec) + "\n")
    return rec


def check_star(P, shoot, ns, alpha=None, kind="old", mutate=None, cache=None, amp=WALL_AMP, wfac=1.0, crate=None):
    out = dict(w=P.w, shoot=shoot, crate=crate, grid=kind, fd={}, complex={}, negative={}, seconds={}, rss_mb={}, grid_info={})
    for n in ns:
        rec = solve_n(P, alpha, n, kind, mutate, cache, amp, wfac)
        out["fd"][n], out["negative"][n], out["complex"][n] = rec["lowest"], rec["negative"], rec["complex"]
        out["seconds"][n], out["rss_mb"][n], out["grid_info"][n] = rec["seconds"], rec["rss_mb"], rec["grid_info"]
        print(f"   n={n}: lowest real FD {out['fd'][n]}, shooting {shoot}, negative {out['negative'][n]}, "
              f"complex {out['complex'][n]}, {rec['seconds']} s, rss {rec['rss_mb']} MB", flush=True)
    if crate:
        out["rel_crate"] = {n: (out["fd"][n] - crate) / crate for n in ns}
    if len(ns) < 3:
        return out
    ok1, d = verdicts(out["fd"], shoot, ns)
    if crate and "extrap_fitted" in d:
        d["rel_extrap_fitted_crate"] = (d["extrap_fitted"] - crate) / crate
    out["F1_plain"] = d["rel_plain"][ns[-1]] <= 3e-2
    ok2 = all(not out["negative"][n] and not out["complex"][n] for n in (ns[0], ns[-1]))
    out["rel"], out["F1"], out["F2"], out["F3"], out["F4"] = d, ok1, ok2, d["F3"], d["F4"]
    return out


def planted():
    """Planted FD sequences with a known limit s0, through verdicts(): each case says which of F1, F3, F4 must hold.
    The limit moved by 30 percent is what the eps mutation does; a first-order and a 2.6-order sequence are what an
    unresolved wall does and a sequence that is not in its asymptotic range; the last has the right order and a plain
    value 1.07 percent off at the largest n (F3 only)."""
    ns = NS_WALL
    s0 = STORED_15
    cases = [("order 2, plain 9e-4 at n = 1100", lambda n: s0 * (1 + 1.1e3 / n ** 2), (True, True, True)),
             ("limit moved by 30 percent", lambda n: 0.7 * s0 * (1 + 1.1e3 / n ** 2), (False, False, True)),
             ("order 1.4", lambda n: s0 * (1 + 88.0 / n ** 1.4), (True, True, False)),
             ("order 2.6", lambda n: s0 * (1 + 3.0e4 / n ** 2.6), (True, True, False)),
             ("order 2, plain 1.07e-2 at n = 1100", lambda n: s0 * (1 + 1.3e4 / n ** 2), (True, False, True))]
    ok = True
    for name, f, want in cases:
        fd = {n: f(n) for n in ns}
        ok1, d = verdicts(fd, s0, ns)
        got = (ok1, d["F3"], d["F4"])
        print(f"selftest planted ({name}): F1 {'holds' if got[0] else 'FIRED'}, F3 {'holds' if got[1] else 'FIRED'}, "
              f"F4 {'holds' if got[2] else 'FIRED'} (p = {d.get('order', float('nan')):.2f}, rel extrapolated "
              f"{d['rel_extrap']:.1e}, plain {d['rel_plain'][ns[-1]]:.1e}); expected {want}: {'ok' if got == want else 'WRONG'}")
        ok &= got == want
    return ok


def smooth_grid_test(P):
    """The wall grid is monotone, ends on r0 and R, puts points in the wall, and is smooth (step_smoothness <= 2.5 for the
    sech^2 map); a top-hat density (C' jumps from 1 to 1 + A at r_half -/+ d/2) has a kink and fires the smoothness test."""
    geom = wall_geometry(P)
    r = wall_grid(geom["r_half"], geom["d"], WALL_AMP)(P, 400)
    sm = step_smoothness(r, geom["d"])
    ok = bool(r[0] == P.r0 and r[-1] == P.R and np.all(np.diff(r) > 0) and sm <= 2.5)
    lo, hi = geom["r_half"] - geom["d"] / 2, geom["r_half"] + geom["d"] / 2
    dens = np.where((np.linspace(P.r0, P.R, 200001) > lo) & (np.linspace(P.r0, P.R, 200001) < hi), 1.0 + WALL_AMP, 1.0)
    xs = np.linspace(P.r0, P.R, 200001)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(xs))])
    r_hat = np.interp(np.linspace(0.0, 1.0, 400) * cum[-1], cum, xs)
    sm_hat = step_smoothness(r_hat, geom["d"])
    print(f"selftest grid: sech^2 map monotone, ends exact, step smoothness {sm:.2f} (limit 2.5), "
          f"{grid_info(r, geom)['in_wall']} of 400 points in the wall; top-hat density step smoothness {sm_hat:.1f}: "
          f"{'FIRED' if sm_hat > 2.5 else 'DID NOT FIRE'}")
    return ok and sm_hat > 2.5


def tables(stars):
    """Markdown tables of a run: every n, and one row per star with the order, the extrapolations and the verdicts."""
    L = ["| α₀ | grid | n | plain FD root | vs shooting | vs #194 | seconds | process peak rss MB |", "|---|---|---|---|---|---|---|---|"]
    for r in stars:
        for n, v in r["fd"].items():
            rc = f"{(v - r['crate']) / r['crate']:+.3e}" if r.get("crate") else "n/a"
            L.append(f"| {r['alpha_c']} | {r['grid']} | {n} | {v:.9e} | {(v - r['shoot']) / r['shoot']:+.3e} | {rc} | "
                     f"{r['seconds'][n]} | {r['rss_mb'][n]} |")
    L += ["", "| α₀ | last three n | fitted order p | Richardson, order p | vs shooting | vs #194 | Richardson, order 2 | vs shooting "
          "| F1 | F2 | F3 | F4 |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in stars:
        if "rel" not in r:
            continue
        d, ns = r["rel"], list(r["fd"])[-3:]
        yn = lambda b: "PASS" if b else "FAIL"
        rc = f"{d['rel_extrap_fitted_crate']:+.3e}" if "rel_extrap_fitted_crate" in d else "n/a"
        L.append(f"| {r['alpha_c']} | {', '.join(map(str, ns))} | {d.get('order', float('nan')):.3f} | "
                 f"{d.get('extrap_fitted', float('nan')):.9e} | {d.get('rel_extrap_fitted', float('nan')):+.3e} | {rc} | "
                 f"{d['extrap']:.9e} | {(d['extrap'] - r['shoot']) / r['shoot']:+.3e} | {yn(r['F1'])} | {yn(r['F2'])} | "
                 f"{yn(r['F3'])} | {yn(r['F4'])} |")
    return "\n".join(L)


def rejudge_log(path):
    """Re-judge the two blocks of a selftest log (n = ..: lowest real FD x, shooting y): the first must pass, the second fire."""
    import re
    blocks, cur = [], []
    for ln in open(path):
        m = re.match(r"\s+n=(\d+): lowest real FD ([\d.e+-]+), shooting ([\d.e+-]+)", ln)
        if m:
            cur.append((int(m[1]), float(m[2]), float(m[3])))
            if len(cur) == 3:
                blocks.append(cur); cur = []
    ok = True
    for i, b in enumerate(blocks):
        fd = {n: v for n, v, _ in b}
        j, d = judge(fd, b[0][2], tuple(n for n, _, _ in b))
        print(f"rejudge {path} block {i} ({'planted star' if i == 0 else 'eps mutation'}): "
              f"{'F1 holds' if j else 'F1 FIRED'}, extrapolated {d['extrap']:.6e}, rel {d['rel_extrap']:.2e}, "
              f"plain {{{', '.join(f'{n}: {v:.3f}' for n, v in d['rel_plain'].items())}}}")
        ok &= (j == (i == 0))
    return ok and len(blocks) == 2


def rejudge_json(path):
    """Re-judge F1 and F2 of an fd.json written before the F1 criterion was changed (the numbers are the same)."""
    d = json.load(open(path))
    ok = True
    for r in d["stars"]:
        ns = tuple(int(n) for n in r["fd"])
        fd = {int(n): v for n, v in r["fd"].items()}
        j, info = judge(fd, r["shoot"], ns)
        f2 = all(not r["negative"][str(n)] and not r["complex"][str(n)] for n in (ns[0], ns[-1]))
        print(f"alpha_c={r['alpha_c']}: F1 {'PASS' if j else 'FAIL'} (extrapolated {info['extrap']:.6e} against shooting "
              f"{r['shoot']:.6e}, rel {info['rel_extrap']:.2e}, plain {{{', '.join(f'{n}: {v:.3f}' for n, v in info['rel_plain'].items())}}}), "
              f"F2 {'PASS' if f2 else 'FAIL'}")
        if "order" in info:
            print(f"    fitted order p = {info['order']:.2f}, extrapolated with it {info['extrap_fitted']:.6e}, "
                  f"relative to shooting {info['rel_extrap_fitted']:+.2e}")
        ok &= j and f2
    return ok


def selftest(snap_dir, ns):
    """Planted sequences, the grid's smoothness (and a kinked grid that must fire), and the selftest star alpha_c = 1.5 on the
    wall grid as it is (F1 to F4 hold) and with the eps mutation (F1 and F3 must fire)."""
    ok = planted()
    ok &= smooth_grid_test(star_of(snap_dir, 1.5, -1))
    for mu in (None, "eps"):
        P = star_of(snap_dir, 1.5, 1 if mu else -1)
        r = check_star(P, STORED_15, ns, 1.5, "wall", mu)
        want = dict(F1=mu is None, F2=True, F3=mu is None, F4=True) if mu is None else dict(F1=False, F3=False)
        got = {k: r[k] for k in want}
        print(f"selftest alpha_c=1.5 mutate={mu}: " + ", ".join(f"{k} {'holds' if v else 'FIRED'}" for k, v in got.items())
              + f" ({r['rel']})")
        ok &= got == want
    return ok


def main():
    argv = sys.argv[1:]
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    assert mutate in (None, "eps", "oldgrid"), mutate
    opt = lambda k, d=None: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{k}=")), d)
    kind = "old" if (mutate == "oldgrid" or opt("grid", "wall") == "old") else "wall"
    amp, wfac, cache = float(opt("amp", WALL_AMP)), float(opt("width-factor", 1.0)), opt("cache")
    opts = {}
    pos = []
    i = 0
    while i < len(argv):
        if argv[i] in ("--alphas", "--ns", "--snap"):
            opts[argv[i]] = argv[i + 1]; i += 2
        elif argv[i].startswith("--"):
            i += 1
        else:
            pos.append(argv[i]); i += 1
    ns = tuple(int(x) for x in opts.get("--ns", ",".join(map(str, NS if kind == "old" else NS_WALL))).split(","))
    if "--rejudge-json" in argv:
        sys.exit(0 if rejudge_json(pos[0]) else 1)
    if "--rejudge-log" in argv:
        sys.exit(0 if rejudge_log(pos[0]) else 1)
    if opt("table"):
        print(tables(json.load(open(opt("table")))["stars"]))
        sys.exit(0)
    if "--selftest" in argv:
        sys.exit(0 if selftest(opts["--snap"], tuple(int(x) for x in opts["--ns"].split(",")) if "--ns" in opts else NS) else 1)
    snap_dir, modes_path, out_path = pos[:3]
    shoot = {round(r["alpha_c"], 4): r["roots"][0] for r in map(json.loads, open(modes_path)) if r["roots"]}
    res, ok = [], True
    for a in [float(x) for x in opts["--alphas"].split(",")]:
        P = star_of(snap_dir, a, 1 if mutate == "eps" else -1)
        print(f"alpha_c={a} w={P.w:.6f} R={P.R:.0f} grid={kind}", flush=True)
        r = check_star(P, shoot[round(a, 4)], ns, a, kind, mutate, cache, amp, wfac, CRATE.get(a))
        r["alpha_c"] = a
        if "rel" not in r:
            print("   fewer than three n: no verdict", flush=True)
        else:
            need = [r["F1"], r["F2"]] + ([r["F4"]] + ([r["F3"]] if a in F3_STARS else []) if (kind == "wall" or mutate == "oldgrid") else [])
            ok &= all(need)
            print(f"   F1 {'PASS' if r['F1'] else 'FAIL'}, F2 {'PASS' if r['F2'] else 'FAIL'}, F3 {'PASS' if r['F3'] else 'FAIL'}"
                  f"{'' if a in F3_STARS else ' (recorded)'}, F4 {'PASS' if r['F4'] else 'FAIL'} (order {r['rel'].get('order', float('nan')):.3f}); "
                  f"rel {r['rel']}", flush=True)
        res.append(r)
        json.dump(dict(mutate=mutate, grid=kind, amp=amp, width_factor=wfac, rel_tol=REL_TOL, plain_tol=PLAIN_TOL,
                       order_band=ORDER_BAND, stars=res), open(out_path, "w"), indent=1, default=str)
    print(tables(res))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
