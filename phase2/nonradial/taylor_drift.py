#!/usr/bin/env python
"""#196: where scipy's polar D(gamma) drifts from #186's Rust Taylor crate as gamma grows.

    python taylor_drift.py star-steps OUT          the crate's star as Taylor steps (crate command `starsteps`), one JSON line per step
    python taylor_drift.py scipy --out=F.jsonl ... scipy's D (PolarProblem) for a list of cases, one JSON line each, resumable
    python taylor_drift.py crate --out-dir=DIR ... the crate's reference D (dd, f64, order 24) at (l, gamma, variant)
    python taylor_drift.py planted --out=F.jsonl   scipy's integrator on a planted system with a known answer
    python taylor_drift.py check [--mutate=NAME]   the checks (each can fail), on the files named with --dir=
    python taylor_drift.py report --dir=DIR        the tables

The scipy path is `polar_solver.PolarProblem` on `background.solve_star`'s star. `DriftProblem` below changes nothing in it
except what a case names: the star it reads (scipy's, or the crate's Taylor steps), M_ext, whether the exterior scalar plane
integrates in vacuum (as the crate does) and atol / the chunk count of `_integrate_plane`. With none named it is
`PolarProblem`, checked bit for bit (check IDENT).
"""
import argparse
import json
import math
import os
import signal
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

OMEGA, EPS = 0.7603, -1.0
VARIANTS = {"base": dict(phi_cut=1e-9), "phi": dict(phi_cut=1e-12)}   # convergence.py's base and `phi_cut 1e-12 (larger r_m)`
# r_m of PolarProblem on scipy's star (taylor_polar.py R_M); the crate's rule gives the same to the last bit (#187, RM)
RM = {"base": 24.10980364018201, "phi": 34.20514015700785}
NS = 30


# ---------------------------------------------------------------------------------------------------------------
# the crate's star as Taylor steps, in the interface PolarProblem reads
# ---------------------------------------------------------------------------------------------------------------
class CrateStar:
    """(alpha, a, phi0, u) from the crate's star: per step the coefficients 0..30 of (P, u, m, Z) = (phi0^2, phi0'/phi0, m, alpha^-2)
    about the step's x0 (`starsteps`), summed in f64. The 20-digit coefficients were produced in double-double."""

    def __init__(self, path, w=OMEGA, eps=EPS, r0=1e-3, R=60.0):
        x0, x1, C = [], [], []
        for line in open(path):
            o = json.loads(line)
            if o["cmd"] == "starstep":
                x0.append(o["x0"]); x1.append(o["x1"])
                C.append([[float(c) for c in f] for f in o["coef"]])
        self.x0, self.x1, self.C = np.array(x0), np.array(x1), np.array(C)
        self.w, self.eps, self.r0, self.R = w, eps, r0, R
        self.k = np.arange(NS + 1)
        assert self.C.shape[1:] == (4, NS + 1) and self.x1[-1] >= R, (self.C.shape, self.x1[-1])

    def state(self, r):
        r = np.atleast_1d(np.asarray(r, dtype=float))
        idx = np.clip(np.searchsorted(self.x0, r, side="right") - 1, 0, len(self.x0) - 1)
        h = r - self.x0[idx]
        return np.einsum("nfk,nk->fn", self.C[idx], h[:, None] ** self.k[None, :])

    def bg(self, r):
        r = np.atleast_1d(np.asarray(r, dtype=float))
        P, u, m, Z = self.state(r)
        return 1.0 / np.sqrt(Z), 1.0 / np.sqrt(1.0 - 2.0 * m / r), np.sqrt(P), u

    def m(self, r):
        return float(self.state(r)[2][0])


class CrateJ:
    """J(r; s) = J0(r) + s^2 J1(r) from the crate's tables (`jtable`): per table step the Taylor coefficients 0..29 of each nonzero entry about the
    step's x0, double-double rounded to 20 digits, summed in f64. The generated J_and_h of polar_matrix_generated.py (the same symbolic source)
    evaluated in double-double on the crate's star, rounded once per coefficient."""

    def __init__(self, path):
        x0, x1, c0, c1 = [], [], [], []
        for line in open(path):
            o = json.loads(line)
            if o["cmd"] == "jtable_head":
                self.pattern = [tuple(p) for p in o["pattern"]]
                self.nb = o["nb"]
            elif o["cmd"] == "jstep":
                x0.append(o["x0"]); x1.append(o["x1"])
                c0.append([[float(c) for c in e] for e in o["c0"]])
                c1.append([[float(c) for c in e] for e in o["c1"]])
        self.x0, self.x1, self.c0, self.c1 = np.array(x0), np.array(x1), np.array(c0), np.array(c1)
        self.k = np.arange(self.nb)
        self.ii = np.array([p[0] for p in self.pattern]); self.jj = np.array([p[1] for p in self.pattern])
        self._s = {}
        self.shift_end = False       # the control `cj_shift`: h measured from the step's end

    def J(self, r, s):
        key = float(s)
        if key not in self._s:
            self._s[key] = self.c0 + (key * key) * self.c1
        i = max(int(np.searchsorted(self.x0, r, side="right")) - 1, 0)
        h = r - (self.x1[i] if self.shift_end else self.x0[i])
        Jm = np.zeros((6, 6))
        Jm[self.ii, self.jj] = self._s[key][i] @ (h ** self.k)
        return Jm


# ---------------------------------------------------------------------------------------------------------------
# PolarProblem with the named changes
# ---------------------------------------------------------------------------------------------------------------
def make_problem_class():
    from scipy.integrate import solve_ivp
    from polar_solver import PolarProblem

    class DriftProblem(PolarProblem):
        """PolarProblem, with (all default: identical code path)
        atol         solve_ivp's atol in `_integrate_plane` (hard-coded 1e-14 there)
        extra_chunks added to `_integrate_plane`'s chunk count (the same problem, another chunk grid: a null control)
        vac_scalar   the exterior scalar plane integrates in vacuum (Schwarzschild of M_ext) at every r, as the crate does;
                     PolarProblem uses the star's J up to r = star.R (= 60), which is every r of that plane
        mext         M_ext replaced after construction (alpha_m and the lapse ratio stay the star's)
        noise_ulp    every entry of every J the integrator evaluates is multiplied by 1 + noise_ulp 2^-53 xi, xi standard normal
                     (numpy default_rng(noise_seed)): rounding noise relative to each entry, planted at a stated amplitude
        jtab         J(r; s) read from the crate's tables (`CrateJ`) in place of the generated J_and_h on the star's values (the interior and
                     the exterior scalar plane's J; the vacuum J of r > R is not replaced)
        chunk_factor the interior plane (the regular plane, from r0) is orthonormalized every 2/gamma divided by chunk_factor: the number of
                     renormalizations is chunk_factor times PolarProblem's
        riccati_rtol, riccati_atol   the tolerances of the Riccati integration of the exterior Zerilli q (`zerilli_q` hard-codes 1e-11 and 1e-14 and
                     ignores `rtol`)
        q_eps        q is multiplied by 1 + q_eps after the integration (a planted error of the exterior column, for D's sensitivity to it)
        noise_row    every nonzero entry J_ij gets the absolute noise noise_row 2^-53 xi max_j |J_ij| (xi standard normal, the row's largest entry):
                     the size `jround` measures for the generated J in f64 (rms 1.0 ulp of the row maximum)"""

        def __init__(self, star, l, rm=None, atol=1e-14, extra_chunks=0, vac_scalar=False, mext=None, noise_ulp=0.0, noise_seed=0, noise_row=0.0, jtab=None,
                     riccati_rtol=1e-11, riccati_atol=1e-14, q_eps=0.0, chunk_factor=1.0, **kw):
            super().__init__(star, l, rm=rm, **kw)
            self.chunk_factor = chunk_factor
            self.riccati_rtol, self.riccati_atol, self.q_eps = riccati_rtol, riccati_atol, q_eps
            self.atol, self.extra_chunks, self.vac_scalar = atol, extra_chunks, vac_scalar
            self.noise_ulp, self.noise_row, self.rng = noise_ulp, noise_row, np.random.default_rng(noise_seed)
            self.jtab = jtab
            if mext is not None:
                self.Mext = float(mext)

        def J(self, r, s):
            Jm = self.jtab.J(r, s) if self.jtab is not None else super().J(r, s)
            if self.noise_ulp:
                Jm = Jm * (1.0 + self.noise_ulp * 2.0 ** -53 * self.rng.standard_normal(Jm.shape))
            if self.noise_row:
                scale = np.abs(Jm).max(axis=1, keepdims=True)
                Jm = Jm + np.where(Jm != 0.0, self.noise_row * 2.0 ** -53 * scale * self.rng.standard_normal(Jm.shape), 0.0)
            return Jm

        def _integrate_plane(self, Y, ra, rb, s, nchunks=None, Jfun=None):
            k = Y.shape[1]
            Jfun = self.J if Jfun is None else Jfun
            if nchunks is None:
                nchunks = int(max(20, abs(rb - ra) * max(1.0, abs(s)) / 2.0))
            if self.chunk_factor != 1.0 and ra == self.r0:
                nchunks = max(1, int(nchunks * self.chunk_factor))
            nchunks += self.extra_chunks
            grid = np.linspace(ra, rb, nchunks + 1)
            Q, ph = self._qr(Y)
            for i in range(nchunks):
                sol = solve_ivp(lambda r, yv: (Jfun(r, s) @ yv.reshape(6, k)).ravel(), (grid[i], grid[i + 1]),
                                Q.ravel(), method="DOP853", rtol=self.rtol, atol=self.atol)
                Q, p = self._qr(sol.y[:, -1].reshape(6, k))
                ph *= p
            return Q, ph

        def zerilli_q(self, s, r_start=None):
            """PolarProblem.zerilli_q, line for line, with the integrator's tolerances and a planted multiplicative error as knobs (defaults: PolarProblem's)"""
            M, lam = self.Mext, (self.l - 1) * (self.l + 2) / 2.0

            def V(r):
                f = 1 - 2 * M / r
                return 2 * f * (lam ** 2 * r ** 2 * ((lam + 1) * r + 3 * M) + 9 * M ** 2 * (lam * r + M)) / (r ** 3 * (lam * r + 3 * M) ** 2)
            if r_start is None:
                r_start = self.rm + 40.0 / abs(s) + 20.0 * self.l / abs(s) + 50.0
            q0 = -np.sqrt(s * s + V(r_start))

            def rhs(rho, q):
                r = np.exp(rho); f = 1 - 2 * M / r
                return r * (s * s + V(r) - q * q) / f
            if np.iscomplexobj(q0) or np.iscomplexobj(s):
                q0 = complex(q0); q0 = q0 if q0.real <= 0 else -q0
                q0 = -np.sqrt(complex(s * s + V(r_start)))
                if (q0 / s).real > 0: q0 = -q0
            sol = solve_ivp(rhs, (np.log(r_start), np.log(self.rm)), [q0], method="DOP853", rtol=self.riccati_rtol, atol=self.riccati_atol)
            q = sol.y[0, -1] if np.iscomplexobj(sol.y) else float(sol.y[0, -1])
            return q * (1.0 + self.q_eps)

        def D(self, s):
            """PolarProblem.D, the same operations in the same order; the planes are kept (self.planes) for the principal angles"""
            Y, py = self.regular_plane(s)
            Z, pz = self.decaying_plane(s)
            self.planes = (Y, Z)
            d = np.linalg.det(np.hstack([Y, Z])) * py * pz
            return d if np.iscomplexobj(d) and not np.isrealobj(s) else float(np.real(d))

        def sines(self):
            """sin of the three principal angles between the regular and the decaying 3-plane at r_m (|D| is their product):
            the singular values of (I - Y Y^T) Z, which is accurate for small angles"""
            Y, Z = self.planes
            R = Z - Y @ (Y.T @ Z)
            return [float(x) for x in np.linalg.svd(R, compute_uv=False)]

        def scalar_plane(self, s):
            w = self.w
            kr = min(np.real(np.sqrt(1 + (s - 1j * w) ** 2)), np.real(np.sqrt(1 + (s + 1j * w) ** 2)))
            Rs = self.rm + 40.0 / kr
            if getattr(self, "Rs_fixed", None) is not None:
                Rs = self.Rs_fixed
            Js = self._Jvac(Rs, s)[2:, 2:]
            lam, vec = np.linalg.eig(Js)
            idx = np.argsort(lam.real)[:2]
            Vinv = np.linalg.inv(vec)
            P = vec[:, idx] @ Vinv[idx, :]
            if not np.iscomplexobj(s):
                P = P.real
            Y = np.zeros((6, 2), dtype=P.dtype); Y[2:, 0] = P[:, 0]; Y[2:, 1] = P[:, 2]
            if self.vac_scalar:
                jf = lambda r, s_: self._Jvac(r, s_)
            else:
                jf = lambda r, s_: self._Jvac(r, s_) if r > self.st.R else self.J(r, s_)
            Q, ph = self._integrate_plane(Y, Rs, self.rm, s, Jfun=jf)
            return Q[2:, :], ph

    return DriftProblem


_cache = {}


def scipy_star():
    if "sci" not in _cache:
        import background as B
        t = time.time()
        _cache["sci"] = B.solve_star(OMEGA, EPS)
        _cache["t_star"] = time.time() - t
    return _cache["sci"]


def crate_j(path):
    if ("j", path) not in _cache:
        _cache[("j", path)] = CrateJ(path)
    return _cache[("j", path)]


def crate_star(path):
    if path not in _cache:
        _cache[path] = CrateStar(path)
    return _cache[path]


# the plants: which star the interior reads, where M_ext comes from, how the exterior scalar plane integrates
PLANTS = {
    "sci":       dict(star="sci",   mext="star",  vac=False),   # PolarProblem as convergence.py builds it
    "crate":     dict(star="crate", mext="star",  vac=False),   # the crate's star and its M_ext in place of scipy's (the issue's planted input)
    "sci_vac":   dict(star="sci",   mext="star",  vac=True),    # scipy's star, the exterior scalar plane in vacuum as the crate integrates it
    "crate_vac": dict(star="crate", mext="star",  vac=True),
    "int_crate": dict(star="crate", mext="sci",   vac=False),   # crate's star in the interior, scipy's M_ext
    "ext_crate": dict(star="sci",   mext="crate", vac=False),   # scipy's star in the interior, the crate's M_ext
    "crate_j":   dict(star="crate", mext="star",  vac=False, j=True),   # the crate's star, M_ext and J tables: J rounded once from double-double
    "crate_j_r13": dict(star="crate", mext="star", vac=False, j=True, rq=(1e-13, 1e-16)),     # as crate_j, the Riccati of q at rtol 1e-13, atol 1e-16 (A5)
    "crate_j_cf025": dict(star="crate", mext="star", vac=False, j=True, cf=0.25),            # as crate_j, 1/4, 1/2, 2, 4, 8 times the renormalizations of the interior plane (A6)
    "crate_j_cf05": dict(star="crate", mext="star", vac=False, j=True, cf=0.5),
    "crate_j_cf2": dict(star="crate", mext="star", vac=False, j=True, cf=2.0),
    "crate_j_cf4": dict(star="crate", mext="star", vac=False, j=True, cf=4.0),
    "crate_j_cf8": dict(star="crate", mext="star", vac=False, j=True, cf=8.0),
    "crate_j_q13": dict(star="crate", mext="star", vac=False, j=True, qeps=1e-13),            # as crate_j, q planted 1e-13 too large (A5)
    "crate_j_q12": dict(star="crate", mext="star", vac=False, j=True, qeps=1e-12),
    "crate_j_vac": dict(star="crate", mext="star", vac=True, j=True),   # as crate_j, the exterior scalar plane in vacuum as the crate integrates it (A4)
}
JTABLE_PATH = [None]


def build(l, variant, plant, rtol, steps_path, atol=1e-14, extra_chunks=0, rm_from=None, noise_ulp=0.0, noise_seed=0, noise_row=0.0):
    """a DriftProblem for the case. rm_from: None (PolarProblem's own grid rule on the plant's star), or 'crate' (the crate's r_m, passed in)"""
    DP = make_problem_class()
    pl = PLANTS[plant]
    star = scipy_star() if pl["star"] == "sci" else crate_star(steps_path)
    kw = dict(rtol=rtol, phi_cut=VARIANTS[variant]["phi_cut"], atol=atol, extra_chunks=extra_chunks, vac_scalar=pl["vac"],
              noise_ulp=noise_ulp, noise_seed=noise_seed, noise_row=noise_row)
    rm = RM[variant] if rm_from == "crate" else None
    if pl.get("j"):
        kw["jtab"] = crate_j(JTABLE_PATH[0])
    if pl.get("rq"):
        kw["riccati_rtol"], kw["riccati_atol"] = pl["rq"]
    if pl.get("qeps"):
        kw["q_eps"] = pl["qeps"]
    if pl.get("cf"):
        kw["chunk_factor"] = pl["cf"]
    pp = DP(star, l, rm=rm, **kw)
    if pl["mext"] != "star":
        other = scipy_star() if pl["mext"] == "sci" else crate_star(steps_path)
        al, a, phi, u = other.bg(np.array([pp.rm]))
        pp.Mext = float(pp.rm * (1 - 1 / a[0] ** 2) / 2)
    return pp


class Stopped(Exception):
    pass


def _alarm(signum, frame):
    raise Stopped()


def run_cases(args):
    """one JSON line per (l, gamma, variant, rtol, plant, atol, extra_chunks) not yet in --out"""
    out = args.out
    done = set()
    if os.path.exists(out):
        for line in open(out):
            if line.startswith("{"):
                o = json.loads(line)
                done.add(case_key(o))
    cases = []
    for rtol in args.rtols:
        for g in args.gammas:
            for v in args.variants:
                for pl in args.plants:
                    for sd in args.noise_seeds:
                        for ex in args.extra_chunks:
                            cases.append(dict(l=args.l, gamma=g, variant=v, rtol=rtol, plant=pl, atol=args.atol, extra_chunks=ex,
                                              rm_from=args.rm_from, noise_ulp=args.noise_ulp, noise_seed=sd, noise_row=args.noise_row))
    signal.signal(signal.SIGALRM, _alarm)
    for c in cases:
        if case_key(c) in done:
            continue
        t0 = time.time()
        rec = dict(c, host=os.uname().nodename, load=os.getloadavg()[0])
        try:
            signal.alarm(int(args.max_seconds))
            pp = build(c["l"], c["variant"], c["plant"], c["rtol"], args.steps, c["atol"], c["extra_chunks"], c["rm_from"], c["noise_ulp"], c["noise_seed"], c["noise_row"])
            t1 = time.time()
            D = pp.D(c["gamma"])
            signal.alarm(0)
            rec.update(status="done", D=float(D), sines=pp.sines(), rm=float(pp.rm), mext=float(pp.Mext), alpha_m=float(pp.alpha_m), lapse_ratio=float(pp.lapse_ratio),
                       wall=time.time() - t1, t_setup=t1 - t0)
        except Stopped:
            rec.update(status="stopped", wall=time.time() - t0, note=f"not finished in {args.max_seconds} s")
        print(json.dumps(rec), flush=True)
        with open(out, "a") as fp:
            fp.write(json.dumps(rec) + "\n")


# ---------------------------------------------------------------------------------------------------------------
# the crate's reference values (taylor_polar.py's `rows` command, #187), through taylor_polar.get_rows
# ---------------------------------------------------------------------------------------------------------------
CRATE_PLAN = [("dd", ["base", "phi", "tol"], ""), ("dd", ["o24", "phio24"], "_o24"), ("f64", ["base", "phi"], "")]


def run_crate(args):
    import taylor_polar as TP
    os.makedirs(args.out_dir, exist_ok=True)
    TP.JDIR = args.out_dir
    plan = list(CRATE_PLAN) + ([("qd", ["base", "phi"], "")] if args.qd else [])
    for lane, variants, tag in plan:
        t = time.time()
        TP.get_rows(args.l, args.qd_gammas if lane == "qd" else args.gammas, lane, variants, tag=tag)
        print(f"crate {lane} {variants}{tag}: {time.time() - t:.1f} s", flush=True)


def load_crate(dirn, l=5):
    """{(lane, variant, gamma): record} from the crate's rows_l{l}_*.jsonl in dirn"""
    out = {}
    for fn in sorted(os.listdir(dirn)):
        if fn.startswith(f"rows_l{l}_") and fn.endswith(".jsonl"):
            for line in open(os.path.join(dirn, fn)):
                if line.startswith("{"):
                    o = json.loads(line)
                    if o["cmd"] == "row":
                        out[(o["lane"], o["variant"], o["gamma"])] = o
    return out


# ---------------------------------------------------------------------------------------------------------------
# a planted system through scipy's integrator: y' = A y, A = taylor_polar.planted_A(gamma), exact D from the invariant subspaces
# ---------------------------------------------------------------------------------------------------------------
def planted_exact(gamma, mp_dps=90):
    """D of the planted system at the converged limit (mpmath, 90 digits; shares no code with scipy's integrator)"""
    import mpmath as mp
    import taylor_polar as TP
    mp.mp.dps = mp_dps
    A = TP.planted_A(gamma)
    QY, sy, _, _ = TP.converged_plane(A, TP.Y0, mp.mpf(24), True)
    QZ, sz, _, _ = TP.converged_plane(A, TP.Z0, -mp.mpf(24), False)
    M = mp.matrix(6, 6)
    for c in range(3):
        for i in range(6):
            M[i, c], M[i, 3 + c] = QY[c][i], QZ[c][i]
    return mp.det(M) * sy * sz


def planted_scipy(gamma, rtol, atol, L, Lz, noise_ulp=0.0, seed=0):
    """scipy's chunked DOP853 plane integration (PolarProblem._integrate_plane, unchanged) on the planted system"""
    import taylor_polar as TP
    DP = make_problem_class()

    class _Star:     # PolarProblem.__init__ wants a star; it is not read by _integrate_plane with a Jfun
        w, eps, r0, R = OMEGA, EPS, 1e-3, 60.0

        def bg(self, r):
            r = np.atleast_1d(np.asarray(r, dtype=float))
            return np.ones_like(r), np.ones_like(r), np.zeros_like(r) + 1e-30, np.zeros_like(r)

    pp = DP(_Star(), 5, rm=L, r0=1e-3, rtol=rtol, atol=atol)
    A = np.array([[float(TP.planted_A(gamma)[i, j]) for j in range(6)] for i in range(6)])
    rng = np.random.default_rng(seed)
    if noise_ulp:
        Jf = lambda r, s: A * (1.0 + noise_ulp * 2.0 ** -53 * rng.standard_normal(A.shape))   # as DriftProblem.J's planted noise
    else:
        Jf = lambda r, s: A
    Y, py = pp._integrate_plane(np.array(TP.Y0, dtype=float).T, 0.0, L, gamma, Jfun=Jf)
    Z, pz = pp._integrate_plane(np.array(TP.Z0, dtype=float).T, L + Lz, L, gamma, Jfun=Jf)
    R = Z - Y @ (Y.T @ Z)
    planted_scipy.sines = [float(x) for x in np.linalg.svd(R, compute_uv=False)]    # the principal angles of the planes scipy produced
    return float(np.linalg.det(np.hstack([Y, Z])) * py * pz)


def run_planted(args):
    import mpmath as mp
    done = set()
    if os.path.exists(args.out):
        for line in open(args.out):
            if line.startswith("{"):
                o = json.loads(line)
                done.add((o["gamma"], o["rtol"], o["atol"], o["L"], o.get("noise_ulp", 0.0), o.get("noise_seed", 0)))
    for rtol in args.rtols:
        for g in args.gammas:
            for sd in args.noise_seeds:
                if (g, rtol, args.atol, args.L, args.noise_ulp, sd) in done:
                    continue
                t = time.time()
                ex = planted_exact(g)
                Lz = 30.0 / g
                D = planted_scipy(g, rtol, args.atol, args.L, Lz, args.noise_ulp, sd)
                rec = dict(gamma=g, rtol=rtol, atol=args.atol, L=args.L, Lz=Lz, D=D, D_exact=mp.nstr(ex, 30), err=float(abs(mp.mpf(D) / ex - 1)),
                           noise_ulp=args.noise_ulp, noise_seed=sd, sines=planted_scipy.sines, wall=time.time() - t, host=os.uname().nodename)
                print(json.dumps(rec), flush=True)
                with open(args.out, "a") as fp:
                    fp.write(json.dumps(rec) + "\n")


# ---------------------------------------------------------------------------------------------------------------
# the declared criteria (negative-mass-raw I196-mac README.md has the same numbers, the reasons, and the computed effect of each mutation)
# ---------------------------------------------------------------------------------------------------------------
CRIT = dict(
    L=5, GAMMAS=[1000.0, 2000.0, 3000.0], RTOLS=[1e-10, 1e-11, 1e-12, 1e-13], VARIANTS=["base", "phi"],
    IDENT_POINT=(2, 10.0),                      # DriftProblem with no knob set is PolarProblem, bit for bit, here
    CJ_RMS_ULP=10.0, CJ_MAX_ULP=100.0,         # the crate's J tables in f64 against the generated J at 60 digits on the exact star, per entry, in ulps
    CS_BAR=1e-14, CS_RADII=[0.002, 0.05, 0.5, 2.0, 5.0, 8.0, 12.0, 16.0, 20.0, 24.10980364018201, 30.0, 34.20514015700785],
    REP_BAR=1e-8,                               # this Mac's scipy D against the win laptop's stored one at (5, 1000)
    REF_BAR=1e-20,                              # the crate's dd D against order 24 at 1e-22 and against quad-double
    PLN0_GAMMAS=[10.0, 100.0], PLN0_BAR=1e-6,   # the planted harness, integrator at rtol 1e-10: gross errors only
    TRUNC_RATIO=0.1, FLOOR_RATIO=0.5,           # gap(rtol 1e-13) / gap(rtol 1e-10)
    PLANT_REMOVES=0.1, PLANT_NONE=0.5,          # gap with the plant / gap without, at the same rtol
    NULL_FACTOR=3.0, MOVE_FLOOR=1e-12,          # a plant moves D if |D_plant / D - 1| > max(3 eta, 1e-12), eta = the null control's change
    PLN_ACCOUNTS=0.3, PLN_NOT=0.03,             # planted-system error / real gap
    NOISE_ACCOUNTS=0.3, NOISE_NOT=0.03,         # planted-noise scatter (1 ulp) / the null scatter eta of the same cell
    NOISE_LINEAR=0.5,                           # scatter at 0.1 ulp <= 0.5 x scatter at 1 ulp
    KINK_REMOVES=0.1, KINK_NONE=0.5,            # eta with the crate's star (N1) / eta with scipy's (N0), in 5 of 6 cells
)
MUTATE = None
RESULTS = []
PLANES_FILES = []     # the planes*.jsonl files of the report's folder (set by the report)


def report(name, ok, text):
    ok = None if ok is None else bool(ok)
    RESULTS.append((name, ok))
    print(f"CHECK {name}: {'SKIPPED' if ok is None else 'PASS' if ok else 'FAIL'}  {text}", flush=True)


def fmt(x):
    return f"{float(x):.2e}"


def classify_rtol(g10, g13):
    """one cell: the gap at rtol 1e-10 and 1e-13"""
    r = g13 / g10
    return "truncation" if r <= CRIT["TRUNC_RATIO"] else ("floor" if r >= CRIT["FLOOR_RATIO"] else "mixed")


def classify_plant(g_without, g_with):
    r = g_with / g_without
    return "removes" if r <= CRIT["PLANT_REMOVES"] else ("none" if r >= CRIT["PLANT_NONE"] else "partly")


def classify_pln(err, gap):
    r = err / gap
    return "accounts" if r >= CRIT["PLN_ACCOUNTS"] else ("not" if r <= CRIT["PLN_NOT"] else "partly")


def load_scipy(d):
    import glob
    out = {}
    for fn in sorted(glob.glob(os.path.join(d, "scipy*.jsonl"))):
        for line in open(fn):
            if line.startswith("{"):
                o = json.loads(line)
                if o.get("status") == "done":
                    out[case_key(o)] = o
    return out


def sget(sc, g, v, rtol, plant="sci", atol=1e-14, extra=0, rm_from=None, l=5, noise=0.0, seed=0, row=0.0):
    return sc.get((l, g, v, rtol, plant, atol, extra, rm_from, noise, seed, row))


def crate_ref(crate, lane, v, g):
    import mpmath as mp
    mp.mp.dps = 60
    return mp.mpf(crate[(lane, v, g)]["d"])


def gap(D, ref):
    import mpmath as mp
    mp.mp.dps = 60
    return float(abs(mp.mpf(D) / ref - 1))


STORED = {"base": ("base (rtol1e-10, phi_cut1e-9, R60)", 1e-10), "tol": ("rtol 1e-12", 1e-12), "phi": ("phi_cut 1e-12 (larger r_m)", 1e-10)}


def stored_win(raw, l=5, g=1000.0):
    """win laptop's scipy D at (l, g): {name: D} from I4-win's partial file"""
    out = {}
    for line in open(os.path.join(raw, "I4-win", f"convergence_l{l}_w0.7603.partial.csv")):
        if line.startswith("["):
            k, gg, v, _ = json.loads(line)
            if gg == g and isinstance(v, float):
                out[k] = v
    return out


def check_IDENT(steps):
    from polar_solver import PolarProblem
    l, g = CRIT["IDENT_POINT"]
    DP = make_problem_class()
    st = scipy_star()
    d0 = PolarProblem(st, l).D(g)
    kw = dict(atol=1e-6) if MUTATE == "ident_atol" else {}
    d1 = DP(st, l, **kw).D(g)
    d2 = DP(st, l, atol=1e-6).D(g)
    d3 = DP(st, l, extra_chunks=1).D(g)
    d4 = DP(st, l, noise_ulp=1.0, noise_seed=1).D(g)
    d5 = DP(st, l, noise_ulp=1.0, noise_seed=1).D(g)
    d6 = DP(st, l, noise_row=1.0, noise_seed=1).D(g)
    d7 = DP(st, l, noise_row=1.0, noise_seed=1).D(g)
    d8 = DP(st, l, q_eps=1e-9).D(g)
    d9 = DP(st, l, riccati_rtol=1e-5).D(g)
    ok = (d0 == d1) and (d2 != d0) and (d3 != d0) and (d4 != d0) and (d4 == d5) and (d6 != d0) and (d6 == d7) and (d8 != d0) and (d9 != d0)
    report("IDENT", ok, f"(l, gamma) = ({l}, {g:g}): PolarProblem D {d0!r}, DriftProblem with no knob {d1!r} (equal: {d0 == d1}); atol 1e-6 moves D by "
           f"{fmt(abs(d2 / d0 - 1))}, one extra chunk by {fmt(abs(d3 / d0 - 1))}, 1 ulp of planted noise by {fmt(abs(d4 / d0 - 1))}, "
           f"1 ulp of the row maximum by {fmt(abs(d6 / d0 - 1))}, q planted 1e-9 off by {fmt(abs(d8 / d0 - 1))}, the Riccati at rtol 1e-5 by {fmt(abs(d9 / d0 - 1))} (each must move it), the same seed again gives the same D: {d4 == d5 and d6 == d7}")


def check_CS(steps):
    import mpmath as mp
    import taylor_polar as TP
    mp.mp.dps = 40
    cs = crate_star(steps)
    if MUTATE == "cs_order":
        cs = CrateStar(steps)
        cs.k = np.arange(NS + 1)
        cs.C = cs.C.copy()
        cs.C[:, :, 9:] = 0.0          # the series cut at order 8
    radii = CRIT["CS_RADII"]
    sv = TP.star_values(TP.star_kw(), radii)
    worst, at = 0.0, None
    for r in radii:
        o = sv[r]
        al, a, phi, u = (x[0] for x in cs.bg(np.array([r])))
        for name, val in (("alpha", al), ("a", a), ("phi0", phi), ("u", u)):
            e = float(abs(mp.mpf(float(val)) / mp.mpf(o[name]) - 1))
            if e > worst:
                worst, at = e, (r, name)
    report("CS", worst <= CRIT["CS_BAR"], f"the crate's star from its dumped Taylor steps in f64 against `starcheck` (double-double) at {len(radii)} radii, 4 functions: "
           f"worst relative {fmt(worst)} at (r, f) = {at} (bar {CRIT['CS_BAR']:.0e})")


def check_CJ(steps, jt):
    """the crate's J tables (CrateJ) against the generated J_and_h at 60 digits on the crate's star at 12 radii and gamma = 1000, 3000, per entry
    in units of 2^-53; J_and_h in f64 (scipy's) against the same at its own f64 inputs is printed beside it"""
    import mpmath as mp
    import taylor_polar as TP
    import background as B
    from polar_matrix_generated import J_and_h
    mp.mp.dps = 60
    f = TP.mp_J()
    cj = CrateJ(jt)
    cj.shift_end = MUTATE == "cj_shift"
    radii = CRIT["CS_RADII"]
    sv = TP.star_values(TP.star_kw(), radii)
    cs = crate_star(steps)
    l, LL = 5, 30
    e_tab, e_gen = [], []
    for g in (1000.0, 3000.0):
        for r in radii:
            o = sv[r]
            Jm, _ = f(mp.mpf(r), mp.mpf(o["alpha"]), mp.mpf(o["a"]), mp.mpf(o["phi0"]), mp.mpf(o["u"]), mp.mpf(OMEGA), mp.mpf(EPS), mp.mpf(g), mp.mpf(LL), mp.mpf(B.LAM), mp.mpf(B.MU))
            Jt = cj.J(r, g)
            al, a, ph, u = (float(x[0]) for x in cs.bg(np.array([r])))
            Jg, _ = J_and_h(r, al, a, ph, u, OMEGA, EPS, g, LL, B.LAM, B.MU)
            Jm2, _ = f(mp.mpf(r), mp.mpf(al), mp.mpf(a), mp.mpf(ph), mp.mpf(u), mp.mpf(OMEGA), mp.mpf(EPS), mp.mpf(g), mp.mpf(LL), mp.mpf(B.LAM), mp.mpf(B.MU))
            for i in range(6):
                for j in range(6):
                    if Jm[i, j] != 0:
                        e_tab.append(float(abs(mp.mpf(float(Jt[i, j])) - Jm[i, j]) / abs(Jm[i, j])) / 2.0 ** -53)
                    if Jm2[i, j] != 0:
                        e_gen.append(float(abs(mp.mpf(float(Jg[i, j])) - Jm2[i, j]) / abs(Jm2[i, j])) / 2.0 ** -53)
    e_tab, e_gen = np.array(e_tab), np.array(e_gen)
    rms, mx = float(np.sqrt(np.mean(e_tab ** 2))), float(e_tab.max())
    report("CJ", rms <= CRIT["CJ_RMS_ULP"] and mx <= CRIT["CJ_MAX_ULP"],
           f"the crate's J tables in f64 against the generated J at 60 digits on the exact star, {e_tab.size} entries (12 radii, gamma 1000 and 3000): "
           f"rms {rms:.2f} ulp, max {mx:.1f} ulp (bars {CRIT['CJ_RMS_ULP']:g}, {CRIT['CJ_MAX_ULP']:g}); the generated J in f64 on its own inputs, same entries: "
           f"rms {float(np.sqrt(np.mean(e_gen ** 2))):.0f} ulp, max {float(e_gen.max()):.0f} ulp")


def check_RMX(steps):
    from polar_solver import PolarProblem
    st, cs = scipy_star(), crate_star(steps)
    rows, ok = [], True
    for v in CRIT["VARIANTS"]:
        cut = 1e-11 if (MUTATE == "rm_cut" and v == "phi") else VARIANTS[v]["phi_cut"]
        r_s = PolarProblem(st, 2, phi_cut=VARIANTS[v]["phi_cut"]).rm
        r_c = PolarProblem(cs, 2, phi_cut=cut).rm
        ok &= (r_s == RM[v]) and (r_c == RM[v])
        rows.append(f"{v}: scipy's star {r_s!r}, the crate's star {r_c!r}, taylor_polar R_M {RM[v]!r}")
    report("RMX", ok, "PolarProblem's r_m on scipy's star and on the crate's star equal to the last bit: " + "; ".join(rows))


def check_REP(sc, raw):
    stored = stored_win(raw)
    rows, worst = [], 0.0
    for key, (name, rtol) in STORED.items():
        v = "phi" if key == "phi" else "base"
        rec = sget(sc, 1000.0, v, rtol)
        if rec is None:
            rows.append(f"{name}: not run")
            continue
        ref = stored[STORED["phi" if (MUTATE == "rep_variant" and key == "base") else key][0]]
        e = abs(rec["D"] / ref - 1)
        worst = max(worst, e)
        rows.append(f"{name}: here {rec['D']:.15e}, win laptop {ref:.15e}, {fmt(e)}")
    if not any("here" in r for r in rows):
        report("REP", None, "no (5, 1000) case present")
        return
    report("REP", worst <= CRIT["REP_BAR"], f"scipy on this Mac against the win laptop's stored scipy D at (5, 1000): worst {fmt(worst)} (bar {CRIT['REP_BAR']:.0e}); " + "; ".join(rows))


def check_REF(crate):
    import mpmath as mp
    mp.mp.dps = 60
    rows, worst, ok = [], 0.0, True
    for g in CRIT["GAMMAS"]:
        for v in CRIT["VARIANTS"]:
            d = crate_ref(crate, "dd", v, g)
            if MUTATE == "ref_tol" and v == "base":
                d = crate_ref(crate, "dd", "tol", g)
            alt = [("o24", crate_ref(crate, "dd", "o24" if v == "base" else "phio24", g))]
            if ("qd", v, g) in crate:
                alt.append(("qd", crate_ref(crate, "qd", v, g)))
            for n, a in alt:
                e = float(abs(d / a - 1))
                worst = max(worst, e)
                ok &= e <= CRIT["REF_BAR"]
                rows.append(f"({g:g}, {v}) dd vs {n} {fmt(e)}")
    report("REF", ok, f"the crate's dd D against order 24 at tol 1e-22 (and quad-double where run): worst {fmt(worst)} (bar {CRIT['REF_BAR']:.0e}); " + "; ".join(rows))


def name_cause(st):
    """st: {'H1': ..., 'H2': ..., 'H3': ..., 'H4': ...} each 'supported', 'ruled out' or 'undecided'. A cause is named only if exactly
    one hypothesis is supported and the others are ruled out; otherwise 'not established'"""
    sup = [h for h, v in st.items() if v == "supported"]
    if len(sup) == 1 and all(v == "ruled out" for h, v in st.items() if h != sup[0]):
        return sup[0]
    return "not established"


def cje_stats(sc, crate, g, v, rtol, atol):
    """signed gaps D / D_crate - 1 of the CJE_N realizations (extra chunks 0 .. CJE_N - 1) of one cell and setting: (list, mean, std ddof 1)"""
    import mpmath as mp
    mp.mp.dps = 60
    ref = crate_ref(crate, "dd", v, g)
    xs = [float(mp.mpf(sget(sc, g, v, rtol, "crate_j", atol, extra=e)["D"]) / ref - 1) for e in range(CJE_N)]
    return xs, float(np.mean(xs)), float(np.std(xs, ddof=1))


def verdicts(sc, crate, plc):
    """the five hypotheses against the numbers, by the declared rules (README, A3 for H1, H3, H5). Returns (statuses, lines)"""
    G, V = CRIT["GAMMAS"], CRIT["VARIANTS"]
    ref = lambda v, g: crate_ref(crate, "dd", v, g)
    cells = [(g, v) for g in G for v in V]
    lines, st = [], {}
    eta0 = {c: abs(sget(sc, c[0], c[1], 1e-10, extra=1)["D"] / sget(sc, c[0], c[1], 1e-10)["D"] - 1) for c in cells}
    eta1 = {c: abs(sget(sc, c[0], c[1], 1e-10, "crate", extra=1)["D"] / sget(sc, c[0], c[1], 1e-10, "crate")["D"] - 1) for c in cells}
    # H1 (A3): truncation controlled by rtol, in the system whose J is correctly rounded (CJE): sigma(rtol 1e-13) / sigma(rtol 1e-10) at atol 1e-14
    try:
        sg = {c: [cje_stats(sc, crate, c[0], c[1], r, a)[2] for (r, a) in CJE_SETTINGS] for c in CJ_CELLS}
        r1 = [sg[c][1] / sg[c][0] for c in CJ_CELLS]
        r5 = [sg[c][2] / sg[c][1] for c in CJ_CELLS]
        st["H1"] = "supported" if all(x <= CRIT["TRUNC_RATIO"] for x in r1) else ("ruled out" if all(x >= CRIT["FLOOR_RATIO"] for x in r1) else "undecided")
        st["H5"] = "supported" if all(x <= CRIT["TRUNC_RATIO"] for x in r5) else ("ruled out" if all(x >= CRIT["FLOOR_RATIO"] for x in r5) else "undecided")
    except TypeError:
        r1 = r5 = "not run"
        st["H1"] = st["H5"] = "undecided"
    f2 = lambda x: ["%.2f" % y for y in x] if x != "not run" else x
    lines.append(f"H1 truncation by rtol (exact-J system, 8 realizations per cell): std(rtol 1e-13) / std(rtol 1e-10) per cell {f2(r1)}; {st['H1']}")
    lines.append(f"H5 truncation by atol: std(atol 1e-17) / std(atol 1e-14) at rtol 1e-13 per cell {f2(r5)}; {st['H5']}")
    # H2: the crate's star and M_ext move D beyond 3 eta, and remove the gap, in the issue's grid (rtol 1e-10)
    mv = [abs(sget(sc, g, v, 1e-10, "crate")["D"] / sget(sc, g, v, 1e-10)["D"] - 1) > max(CRIT["NULL_FACTOR"] * eta0[(g, v)], CRIT["MOVE_FLOOR"]) for g, v in cells]
    pl = [classify_plant(gap(sget(sc, g, v, 1e-10)["D"], ref(v, g)), gap(sget(sc, g, v, 1e-10, "crate")["D"], ref(v, g))) for g, v in cells]
    st["H2"] = "supported" if all(mv) and all(x == "removes" for x in pl) else ("ruled out" if sum(mv) <= 1 else "undecided")
    lines.append(f"H2 the star and M_ext as inputs: the crate's star moves D beyond 3 eta in {sum(mv)} of 6 cells; the gap at rtol 1e-10 with the plant {pl}; {st['H2']}")
    # H3 (A3): rounding in the generated J_and_h: the crate's J tables against J_and_h on the crate's star, the realization scatter eta of the same cells
    try:
        etaj = {c: abs(sget(sc, c[0], c[1], 1e-10, "crate_j", extra=1)["D"] / sget(sc, c[0], c[1], 1e-10, "crate_j")["D"] - 1) for c in CJ_CELLS}
        rj = [etaj[c] / eta1[c] for c in CJ_CELLS]
        st["H3"] = "supported" if all(x <= CRIT["KINK_REMOVES"] for x in rj) else ("ruled out" if all(x >= CRIT["KINK_NONE"] for x in rj) else "undecided")
    except TypeError:
        rj, st["H3"] = "not run", "undecided"
    lines.append(f"H3 rounding in the generated J_and_h: eta(crate J tables) / eta(J_and_h), both on the crate's star (cells 1000 base, 1000 phi, 3000 base) {f2(rj)}; {st['H3']}")
    # H6 (A4): the exterior scalar plane through the star's J (couplings proportional to phi0 kept) against vacuum, at (3000, base), rtol 1e-13, atol 1e-14
    try:
        import mpmath as mp3
        mp3.mp.dps = 60
        rf = crate_ref(crate, "dd", "base", 3000.0)
        mv_ = float(np.mean([float(mp3.mpf(sget(sc, 3000.0, "base", 1e-13, "crate_j_vac", extra=e)["D"]) / rf - 1) for e in range(CJE_N)]))
        mn_ = cje_stats(sc, crate, 3000.0, "base", 1e-13, 1e-14)[1]
        q6 = abs(mv_) / abs(mn_)
        st["H6"] = "supported" if q6 <= 0.3 else ("ruled out" if q6 >= 0.7 else "undecided")
        lines.append(f"H6 the exterior scalar plane through the star's J against vacuum, (3000, base) rtol 1e-13: mean signed gap {mn_:+.2e} through the star's J, {mv_:+.2e} in vacuum, ratio {q6:.2f}; {st['H6']}")
    except TypeError:
        st["H6"] = "undecided"
        lines.append("H6 the exterior scalar plane through the star's J against vacuum: not run; undecided")
    # H7 (A5, rebased in A6 on CJQ): the Riccati integration of the exterior q (error 6e-14 relative, read from the stored files) times D's measured sensitivity to q
    # (planted q errors 1e-13 and 1e-12, (3000, base)) against the bias of CJE at (3000, base), rtol 1e-13, atol 1e-14
    try:
        d0q = sget(sc, 3000.0, "base", 1e-10, "crate_j", extra=0)["D"]
        sens = max(abs(sget(sc, 3000.0, "base", 1e-10, pl)["D"] / d0q - 1) / eps for pl, eps in (("crate_j_q13", 1e-13), ("crate_j_q12", 1e-12)))
        bias = abs(cje_stats(sc, crate, 3000.0, "base", 1e-13, 1e-14)[1])
        t7 = sens * 6e-14 / bias
        st["H7"] = "supported" if t7 >= 0.3 else ("ruled out" if t7 <= 0.03 else "undecided")
        lines.append(f"H7 the Riccati of the exterior q (hard-coded rtol 1e-11): D's sensitivity to q's relative error {sens:.3g}, times q's error 6e-14, over CJE's bias at (3000, base) {bias:.2e}: {t7:.1e}; {st['H7']}")
    except (TypeError, ZeroDivisionError):
        st["H7"] = "undecided"
        lines.append("H7 the Riccati of the exterior q: not run; undecided")
    # H8 (A6): roundoff accumulation of the interior plane's renormalizations: median eps_Y against the number of renormalizations (factor 1/4 .. 8) at (1000, base), rtol 1e-13
    try:
        med = {}
        for fn in PLANES_FILES:
            for x in open(fn):
                if x.startswith("{"):
                    o = json.loads(x)
                    if o["gamma"] == 1000.0 and o["variant"] == "base" and o["rtol"] == 1e-13:
                        f = {"crate_j": 1.0, "crate_j_cf025": 0.25, "crate_j_cf05": 0.5, "crate_j_cf2": 2.0, "crate_j_cf4": 4.0, "crate_j_cf8": 8.0}.get(o["plant"])
                        if f is not None:
                            med.setdefault(f, []).append(o["eps_y"])
        m = {f: float(np.median(v)) for f, v in med.items()}
        up = m[8.0] / m[1.0]
        down = m[0.25] / m[1.0]
        flat = max(m[0.25], m[1.0], m[8.0]) / min(m[0.25], m[1.0], m[8.0]) < 1.3
        st["H8"] = "supported" if up >= 2.0 and down <= 0.7 else ("ruled out" if flat else "undecided")
        lines.append(f"H8 roundoff of the interior renormalizations: median eps_Y at 8x the renormalizations over 1x {up:.2f}, at 1/4x over 1x {down:.2f}; {st['H8']}")
    except (KeyError, TypeError, FileNotFoundError):
        st["H8"] = "undecided"
        lines.append("H8 roundoff of the interior renormalizations: not run; undecided")
    # H4: the BVP star's kinks make the integrator's error erratic: eta falls when the star is smooth
    rr = [eta1[c] / eta0[c] for c in cells]
    nlow = sum(1 for x in rr if x <= CRIT["KINK_REMOVES"])
    nhigh = sum(1 for x in rr if x >= CRIT["KINK_NONE"])
    st["H4"] = "supported" if nlow >= 5 else ("ruled out" if nhigh >= 5 else "undecided")
    lines.append(f"H4 the BVP star's kinks: eta(crate star) / eta(scipy star) per cell {f2(rr)}; {st['H4']}")
    return st, lines


def check_CLS():
    syn_trunc = (1e-8, 1e-11)      # gap falls with rtol
    syn_floor = (1e-8, 0.9e-8)
    syn_mixed = (1e-8, 2e-9)
    a, b, c = (classify_rtol(*x) for x in (syn_trunc, syn_floor, syn_mixed))
    if MUTATE == "cls_swap":
        a, b = b, a
    p = (classify_plant(1e-8, 1e-10), classify_plant(1e-8, 0.9e-8), classify_plant(1e-8, 2e-9))
    q = (classify_pln(1e-8, 1e-8), classify_pln(1e-11, 1e-8), classify_pln(1e-9, 1e-8))
    S, Rr, U = "supported", "ruled out", "undecided"
    nc = (name_cause(dict(H1=S, H2=Rr, H3=Rr, H4=Rr)), name_cause(dict(H1=U, H2=Rr, H3=Rr, H4=Rr)), name_cause(dict(H1=S, H2=S, H3=Rr, H4=Rr)),
          name_cause(dict(H1=Rr, H2=Rr, H3=S, H4=Rr)))
    if MUTATE == "cls_swap":
        nc = (nc[1],) + nc[1:]
    ok = ((a, b, c) == ("truncation", "floor", "mixed") and p == ("removes", "none", "partly") and q == ("accounts", "not", "partly")
          and nc == ("H1", "not established", "not established", "H3"))
    report("CLS", ok, f"the classifiers and the naming rule on synthetic tables with known labels: rtol curve {(a, b, c)}, plant {p}, planted system {q}, cause {nc}")


def check_PLN0():
    import mpmath as mp
    worst = 0.0
    for g in CRIT["PLN0_GAMMAS"]:
        ex = planted_exact(g)
        if MUTATE == "pln_sign":
            ex = -ex
        D = planted_scipy(g, 1e-10, 1e-14, 24.1, 30.0 / g)
        worst = max(worst, float(abs(mp.mpf(D) / ex - 1)))
    report("PLN0", worst <= CRIT["PLN0_BAR"], f"scipy's integrator on the planted system (taylor_polar's P1, L = 24.1) at gamma = {CRIT['PLN0_GAMMAS']} against the invariant subspaces at 90 digits: "
           f"worst {fmt(worst)} (bar {CRIT['PLN0_BAR']:.0e})")


def check_COMPLETE(sc, crate, need):
    have = dict(sc)
    if MUTATE == "drop_cell":
        have.pop(next(iter(need)), None)
    miss = [k for k in need if k not in have]
    report("COMPLETE", not miss, f"{len(need) - len(miss)} of {len(need)} declared scipy cases present and finished" + (f"; missing {miss[:6]}" if miss else ""))


# ---------------------------------------------------------------------------------------------------------------
# the declared grid and the checks and tables over it
# ---------------------------------------------------------------------------------------------------------------
def K(g, v, rtol, plant="sci", atol=1e-14, extra=0, noise=0.0, seed=0, row=0.0):
    """a scipy case's key (case_key's tuple), l = 5, r_m by PolarProblem's own rule"""
    return (5, g, v, rtol, plant, atol, extra, None, noise, seed, row)


CJ_CELLS = [(1000.0, "base"), (1000.0, "phi"), (3000.0, "base")]
CJE_SETTINGS = [(1e-10, 1e-14), (1e-13, 1e-14), (1e-13, 1e-17)]     # (rtol, atol)
CJE_N = 8                                                           # realizations: extra_chunks 0 .. 7
CJN_NOISE = [("noise", u) for u in (1.0, 10.0, 100.0)] + [("row", u) for u in (0.01, 0.1)]


def grid_cases():
    """every scipy case the issue and this note's additions declare: {name: [case_key, ...]}. CORE is what COMPLETE requires; the others
    (X...) are run after it, in the order of this table, and reported whatever they show. A3 moved NOISE and NOISEROW out of the core
    (not run) and added CJE and CJN."""
    G, V, R = CRIT["GAMMAS"], CRIT["VARIANTS"], CRIT["RTOLS"]
    out = {}
    out["P0"] = [K(g, v, r) for r in R for g in G for v in V]                                    # the issue: scipy's star, 4 rtol, 3 gamma, 2 variants
    out["P1"] = [K(g, v, 1e-10, "crate") for g in G for v in V]                                  # the issue: the crate's star and M_ext (A3: rtol 1e-10 only in the core)
    out["N0"] = [K(g, v, 1e-10, extra=1) for g in G for v in V]                                  # null control: one extra chunk
    out["N1"] = [K(g, v, 1e-10, "crate", extra=1) for g in G for v in V]
    out["CJE"] = [K(g, v, r, "crate_j", a, extra=e) for (g, v) in CJ_CELLS for (r, a) in CJE_SETTINGS for e in range(CJE_N)]      # A3
    out["CJN"] = [K(1000.0, "base", 1e-10, "crate_j", noise=u, seed=sd) for (kind, u) in CJN_NOISE if kind == "noise" for sd in (1, 2, 3, 4)]   # A3, A6: per entry only
    out["X_CJN_ROW"] = [K(1000.0, "base", 1e-10, "crate_j", row=u, seed=sd) for (kind, u) in CJN_NOISE if kind == "row" for sd in (1, 2, 3, 4)]   # A6: 0.01 ulp took 500 s a case, not core
    out["CJV"] = [K(g, v, 1e-13, "crate_j_vac", extra=e) for (g, v) in CJ_CELLS for e in range(CJE_N)]                                      # A4
    out["X_CJR"] = [K(g, v, 1e-13, "crate_j_r13", extra=e) for (g, v) in CJ_CELLS for e in range(CJE_N)]                                     # A5, A6: not core
    out["CJQ"] = [K(g, "base", 1e-10, pl) for g in (1000.0, 3000.0) for pl in ("crate_j_q13", "crate_j_q12")]                                 # A5
    out["X_P1_13"] = [K(g, v, 1e-13, "crate") for g in G for v in V]
    out["X_ATOL"] = [K(1000.0, v, 1e-13, atol=1e-17) for v in V] + [K(3000.0, "base", 1e-13, atol=1e-17)]
    out["X_N0R13"] = [K(1000.0, v, 1e-13, extra=1) for v in V] + [K(3000.0, "base", 1e-13, extra=1)]
    out["X_P2"] = [K(g, v, 1e-10, "sci_vac") for g in (1000.0, 3000.0) for v in V]
    out["X_P3"] = [K(3000.0, "base", 1e-10, pl) for pl in ("int_crate", "ext_crate")]
    out["X_P1R"] = [K(g, v, r, "crate") for r in (1e-11, 1e-12) for g in G for v in V]
    out["X_NOISE"] = ([K(1000.0, "base", 1e-10, noise=1.0, seed=s) for s in (1, 2, 3)] + [K(1000.0, "base", 1e-10, noise=0.1, seed=s) for s in (1, 2)]
                      + [K(3000.0, "base", 1e-10, noise=1.0, seed=s) for s in (1, 2)])
    return out


CORE = ["P0", "P1", "N0", "N1", "CJE", "CJN", "CJV", "CJQ"]


def run_checks(args):
    global MUTATE
    MUTATE = args.mutate
    only = set(args.only.split(",")) if args.only else None
    d = args.dir
    steps = args.steps
    sc = load_scipy(d)
    crate = load_crate(args.crate_dir or d)
    want = lambda n: only is None or n in only
    if want("IDENT"):
        check_IDENT(steps)
    if want("CS"):
        check_CS(steps)
    if want("RMX"):
        check_RMX(steps)
    if want("CJ"):
        check_CJ(steps, args.jtable)
    if want("REP"):
        check_REP(sc, args.raw)
    if want("REF"):
        check_REF(crate)
    if want("CLS"):
        check_CLS()
    if want("PLN0"):
        check_PLN0()
    if want("COMPLETE"):
        need = [k for n, cases in grid_cases().items() if n in CORE for k in cases]
        if args.synthetic:      # a complete set of placeholder records: the check on data it must pass, and fail under drop_cell
            sc = {k: dict(status="done") for k in need}
        check_COMPLETE(sc, crate, need)
    npass = sum(1 for _, ok in RESULTS if ok is True)
    nfail = sum(1 for _, ok in RESULTS if ok is False)
    nskip = [n for n, ok in RESULTS if ok is None]
    print(f"SUMMARY: {npass} passed, {nfail} failed, {len(nskip)} skipped{(' (' + ', '.join(nskip) + ')') if nskip else ''} of {len(RESULTS)}"
          + (f"  [mutation {MUTATE}]" if MUTATE else ""))
    sys.exit(1 if nfail else 0)


def run_report(args):
    import mpmath as mp
    mp.mp.dps = 60
    sc = load_scipy(args.dir)
    crate = load_crate(args.crate_dir or args.dir)
    G, V, R = CRIT["GAMMAS"], CRIT["VARIANTS"], CRIT["RTOLS"]
    ref = lambda v, g: crate_ref(crate, "dd", v, g)
    P = lambda *a, **k: print(*a, **k)

    P("# crate reference D, l = 5 (taylor_polar `rows`, double-double, order 30, tol 1.2e-30), and its own spread")
    P(f"{'gamma':>6s} {'variant':>7s} {'D (dd)':>22s} {'dd/o24-1':>10s} {'dd/qd-1':>10s} {'f64/dd-1':>10s} {'tol1e-12/dd-1':>14s}")
    for g in G:
        for v in V:
            d = ref(v, g)
            o = crate_ref(crate, "dd", "o24" if v == "base" else "phio24", g) if ("dd", "o24" if v == "base" else "phio24", g) in crate else None
            q = crate_ref(crate, "qd", v, g) if ("qd", v, g) in crate else None
            f = crate_ref(crate, "f64", v, g) if ("f64", v, g) in crate else None
            t = crate_ref(crate, "dd", "tol", g) if v == "base" and ("dd", "tol", g) in crate else None
            fm = lambda x: f"{float(abs(x / d - 1)):10.1e}" if x is not None else f"{'-':>10s}"
            P(f"{g:6g} {v:>7s} {mp.nstr(d, 17):>22s} {fm(o)} {fm(q)} {fm(f)} {fm(t) if t is not None else '-':>14s}")

    def block(title, plant, rtols, extra=0, atol=1e-14):
        P(f"\n# {title}")
        P(f"{'gamma':>6s} {'variant':>7s} " + " ".join(f"{'rtol %g' % r:>22s}" for r in rtols))
        for g in G:
            for v in V:
                cells = []
                for r in rtols:
                    rec = sget(sc, g, v, r, plant, atol, extra)
                    cells.append(f"{rec['D']:+.12e} {gap(rec['D'], ref(v, g)):9.1e}"[:22] if rec else f"{'-':>22s}")
                row = []
                for r in rtols:
                    rec = sget(sc, g, v, r, plant, atol, extra)
                    row.append(f"{gap(rec['D'], ref(v, g)):22.2e}" if rec else f"{'-':>22s}")
                P(f"{g:6g} {v:>7s} " + " ".join(row))

    block("P0: scipy's gap |D_scipy / D_crate(dd) - 1| against rtol (scipy's star, atol 1e-14, one realization per cell)", "sci", R)
    block("P1: the same with the crate's star and its M_ext in PolarProblem (r_m the same grid point)", "crate", [1e-10, 1e-13])
    block("NULL: P0 with one extra chunk (the same problem on another chunk grid), rtol 1e-10", "sci", [1e-10], extra=1)
    block("N1: P1 with one extra chunk, rtol 1e-10", "crate", [1e-10], extra=1)
    block("CJ: the crate's star, M_ext and J tables (J rounded once from double-double), rtol 1e-10", "crate_j", [1e-10])
    block("CJ null: the same with one extra chunk", "crate_j", [1e-10], extra=1)
    block("P2: scipy's star, the exterior scalar plane in vacuum as the crate integrates it, rtol 1e-10", "sci_vac", [1e-10])

    P("\n# every realization per cell, signed D/D_crate - 1 (atol 1e-14, no planted noise): scipy's star (P0 at each rtol, N0, X_N0R13) and the crate's star (P1, N1, X_P1R)."
      "\n# n, mean, standard deviation (ddof 1), and mean / (std / sqrt n): a mean beyond about 2 says the realizations share an offset")
    for plant, title in (("sci", "scipy's star"), ("crate", "the crate's star")):
        for g in G:
            for v in V:
                xs = []
                for k, r in sorted(sc.items(), key=lambda kv: (kv[0][3], kv[0][6])):
                    if k[1] == g and k[2] == v and k[4] == plant and k[5] == 1e-14 and k[8] == 0.0 and k[10] == 0.0:
                        xs.append(float(mp.mpf(r["D"]) / ref(v, g) - 1))
                if len(xs) >= 2:
                    m, sd = float(np.mean(xs)), float(np.std(xs, ddof=1))
                    P(f"  {title:>16s} gamma {g:g} {v:>4s}: n {len(xs)}  mean {m:+.2e}  std {sd:.2e}  mean/(std/sqrt n) {m / (sd / np.sqrt(len(xs))):+.1f}   values " + " ".join(f"{x:+.1e}" for x in xs))

    P("\n# the rtol curve per cell: gap(1e-13) / gap(1e-10) and its label (truncation <= %g, floor >= %g)" % (CRIT["TRUNC_RATIO"], CRIT["FLOOR_RATIO"]))
    labels = []
    for g in G:
        for v in V:
            a, b = sget(sc, g, v, 1e-10), sget(sc, g, v, 1e-13)
            if a and b:
                g10, g13 = gap(a["D"], ref(v, g)), gap(b["D"], ref(v, g))
                lab = classify_rtol(g10, g13)
                labels.append(lab)
                P(f"  gamma {g:g} {v}: {g13:.1e} / {g10:.1e} = {g13 / g10:.2f}  {lab}")
    P(f"  cells: {len(labels)}; truncation {labels.count('truncation')}, floor {labels.count('floor')}, mixed {labels.count('mixed')}")

    P("\n# realization noise: |D(extra chunk) / D - 1| at rtol 1e-10, against the gap")
    eta = {}
    for g in G:
        for v in V:
            a, n = sget(sc, g, v, 1e-10), sget(sc, g, v, 1e-10, extra=1)
            if a and n:
                eta[(g, v)] = abs(n["D"] / a["D"] - 1)
                P(f"  gamma {g:g} {v}: eta {eta[(g, v)]:.1e}, gap {gap(a['D'], ref(v, g)):.1e}, gap with the extra chunk {gap(n['D'], ref(v, g)):.1e}")

    P("\n# planted inputs: D_plant / D_scipy - 1 against 3 eta (and 1e-12), and the gap with the plant against the gap without")
    for plant, rtols in (("crate", (1e-10, 1e-13)), ("crate_j", (1e-10,)), ("sci_vac", (1e-10,)), ("int_crate", (1e-10,)), ("ext_crate", (1e-10,))):
        for r in rtols:
            for g in G:
                for v in V:
                    a, b = sget(sc, g, v, r), sget(sc, g, v, r, plant)
                    if a and b:
                        mv = abs(b["D"] / a["D"] - 1)
                        e = eta.get((g, v))
                        moves = (mv > max(CRIT["NULL_FACTOR"] * e, CRIT["MOVE_FLOOR"])) if e is not None else None
                        g0, g1 = gap(a["D"], ref(v, g)), gap(b["D"], ref(v, g))
                        P(f"  {plant:>9s} rtol {r:g} gamma {g:g} {v}: D moves {mv:.1e} (3 eta {CRIT['NULL_FACTOR'] * e if e is not None else float('nan'):.1e}; moves D: {moves}); "
                          f"gap {g0:.1e} -> {g1:.1e} ({g1 / g0:.2f}, {classify_plant(g0, g1)})")

    P("\n# conditioning: sines of the principal angles between the regular and the decaying plane (scipy, P0 rtol 1e-10), |D| = product; "
      "plane error = gap * min sine")
    for g in G:
        for v in V:
            a = sget(sc, g, v, 1e-10)
            if a and "sines" in a:
                sn = a["sines"]
                P(f"  gamma {g:g} {v}: sines {sn[0]:.2e} {sn[1]:.2e} {sn[2]:.2e}, product/|D| {sn[0] * sn[1] * sn[2] / abs(a['D']):.6f}, "
                  f"gap {gap(a['D'], ref(v, g)):.1e}, gap * min sine {gap(a['D'], ref(v, g)) * min(sn):.1e}, lapse_ratio - 1 {a['lapse_ratio'] - 1:.1e}")

    P("\n# atol: scipy's star, rtol 1e-13, atol 1e-14 (P0) against atol 1e-17")
    for g, v in [(1000.0, "base"), (1000.0, "phi"), (3000.0, "base")]:
        a, b = sget(sc, g, v, 1e-13), sget(sc, g, v, 1e-13, atol=1e-17)
        if a and b:
            P(f"  gamma {g:g} {v}: gap {gap(a['D'], ref(v, g)):.1e} -> {gap(b['D'], ref(v, g)):.1e}; D moves {abs(b['D'] / a['D'] - 1):.1e}")

    import glob as _glob
    prs = []
    PLANES_FILES[:] = sorted(_glob.glob(os.path.join(args.dir, "planes*.jsonl")))
    for fn in PLANES_FILES:
        prs += [json.loads(x) for x in open(fn) if x.startswith("{")]
    if prs:
        P("\n# the planes: sine of the largest principal angle between scipy's plane and the crate's double-double plane at r_m (interior Y, exterior Z, and Z's metric direction and scalar plane)")
        P(f"{'gamma':>6s} {'variant':>7s} {'plant':>14s} {'rtol':>6s} {'extra':>5s} {'eps_Y':>9s} {'eps_Z':>9s} {'eps_met':>9s} {'eps_sca':>9s} {'sin min':>9s} {'signed gap':>11s}")
        for o in prs:
            rfv = ref(o["variant"], o["gamma"]) if ("dd", o["variant"], o["gamma"]) in crate else None
            P(f"{o['gamma']:6g} {o['variant']:>7s} {o['plant']:>14s} {o['rtol']:6.0e} {o['extra_chunks']:5d} {o['eps_y']:9.1e} {o['eps_z']:9.1e} {o['eps_metric']:9.1e} {o['eps_scalar']:9.1e} {min(o['sines']):9.1e} "
              + (f"{float(mp.mpf(o['D']) / rfv - 1):+11.2e}" if rfv is not None else f"{'-':>11s}"))
        P("# medians of eps_Y per (gamma, variant, plant, rtol)")
        grp = {}
        for o in prs:
            grp.setdefault((o["gamma"], o["variant"], o["plant"], o["rtol"]), []).append(o["eps_y"])
        for k, v in grp.items():
            P(f"  {k}: median eps_Y {float(np.median(v)):.2e} over {len(v)} realizations")
    # the gamma^2 reading: eps_Y ~ gamma, sin theta_min ~ 1/gamma, so gap ~ eps_Y / sin theta_min ~ A (gamma / 1000)^2 with A measured at gamma = 1000
    try:
        A = {}
        for v, (plant, rt) in (("base", ("crate_j", 1e-13)), ("phi", ("crate_j", 1e-13))):
            eps = [o["eps_y"] for o in prs if o["gamma"] == 1000.0 and o["variant"] == v and o["plant"] == plant and o["rtol"] == rt]
            smin = [min(o["sines"]) for o in prs if o["gamma"] == 1000.0 and o["variant"] == v and o["plant"] == plant and o["rtol"] == rt]
            A[v] = float(np.median(eps)) / smin[0]
        P(f"\n# the gamma^2 reading: A = median eps_Y / sin theta_min at gamma = 1000 (planes, rtol 1e-13): base {A['base']:.2e}, phi {A['phi']:.2e}; predicted gap A (gamma/1000)^2 "
          f"against the stored comparisons of #187 (the crate's dd against the win laptop's stored scipy D at rtol 1e-10, one realization each; l = 5 is the star's l, l = 6 has other angles)")
        P(f"{'l':>2s} {'gamma':>7s} {'column':>6s} {'stored gap':>11s} {'predicted':>10s} {'ratio':>6s}")
        for l_ in (5, 6):
            rows = {}
            for line in open(os.path.join(args.raw, "I187-mac", "jsonl", f"rows_l{l_}_dd.jsonl")):
                o = json.loads(line)
                if o["cmd"] == "row":
                    rows[(o["gamma"], o["variant"])] = float(o["d_f64"])
            sf = {}
            for folder in ("I4-win", "I114-win"):
                fn = os.path.join(args.raw, folder, f"convergence_l{l_}_w0.7603.partial.csv")
                if os.path.exists(fn):
                    for line in open(fn):
                        if line.startswith("["):
                            k, g_, v_, _ = json.loads(line)
                            sf[(k, g_)] = v_
            for g_ in (137.0, 300.0, 1000.0, 3000.0, 6000.0, 12000.0):
                for col, vv in (("base", "base"), ("phi", "phi")):
                    name = STORED["base"][0] if col == "base" else STORED["phi"][0]
                    if (g_, vv) in rows and (name, g_) in sf:
                        gp = abs(rows[(g_, vv)] / sf[(name, g_)] - 1)
                        pr = A[col] * (g_ / 1000.0) ** 2
                        P(f"{l_:2d} {g_:7g} {col:>6s} {gp:11.1e} {pr:10.1e} {gp / pr:6.2f}")
    except (KeyError, IndexError, FileNotFoundError, ZeroDivisionError) as e:
        P(f"\n# the gamma^2 reading: not computed ({type(e).__name__}: {e})")
    pl = os.path.join(args.dir, "planted.jsonl")
    plc = {}
    if os.path.exists(pl):
        P("\n# scipy's integrator on the planted system (taylor_polar P1's A, L = 24.1), error against the invariant subspaces at 90 digits")
        for line in open(pl):
            o = json.loads(line)
            nz = o.get("noise_ulp", 0.0)
            P(f"  gamma {o['gamma']:g} rtol {o['rtol']:g} atol {o['atol']:g}" + (f" planted noise {nz:g} ulp seed {o['noise_seed']}" if nz else "")
              + f": D {o['D']:+.10e} exact {o['D_exact'][:16]}  error {o['err']:.1e}"
              + (f"  sines {o['sines'][0]:.2e} {o['sines'][1]:.2e} {o['sines'][2]:.2e}, error * min sine {o['err'] * min(o['sines']):.1e}" if "sines" in o else "")
              + f"  ({o['wall']:.0f} s)")
            if not nz:
                plc[(o["gamma"], o["rtol"])] = o["err"]

    P("\n# CJE: the exact-J system (crate's star, M_ext, J tables), 8 realizations (extra chunks 0 .. 7) per cell and setting: signed D/D_crate - 1")
    P(f"{'cell':>14s} {'rtol':>7s} {'atol':>7s} {'mean':>10s} {'std':>10s} {'t=mean/(std/sqrt n)':>20s}   realizations")
    for (g, v) in CJ_CELLS:
        for (r, a) in CJE_SETTINGS:
            try:
                xs, m, sd = cje_stats(sc, crate, g, v, r, a)
                P(f"{'%g %s' % (g, v):>14s} {r:7.0e} {a:7.0e} {m:+10.2e} {sd:10.2e} {m / (sd / np.sqrt(len(xs))):+20.1f}   " + " ".join(f"{x:+.1e}" for x in xs))
            except TypeError:
                P(f"{'%g %s' % (g, v):>14s} {r:7.0e} {a:7.0e}   not run")
    P("\n# CJV: as CJE with the exterior scalar plane in vacuum (crate_j_vac), rtol 1e-13, atol 1e-14")
    import mpmath as mp4
    for (g, v) in CJ_CELLS:
        xs = []
        for e in range(CJE_N):
            rec = sget(sc, g, v, 1e-13, "crate_j_vac", extra=e)
            if rec:
                xs.append(float(mp4.mpf(rec["D"]) / ref(v, g) - 1))
        if len(xs) >= 2:
            m, sd = float(np.mean(xs)), float(np.std(xs, ddof=1))
            P(f"  {'%g %s' % (g, v):>14s}: n {len(xs)} mean {m:+.2e} std {sd:.2e} t {m / (sd / np.sqrt(len(xs))):+.1f}   " + " ".join(f"{x:+.1e}" for x in xs))
    P("\n# CJR: as CJE with the Riccati of the exterior q at rtol 1e-13, atol 1e-16 (crate_j_r13), interior rtol 1e-13, atol 1e-14")
    import mpmath as mp6
    for (g, v) in CJ_CELLS:
        xs = []
        for e in range(CJE_N):
            rec = sget(sc, g, v, 1e-13, "crate_j_r13", extra=e)
            if rec:
                xs.append(float(mp6.mpf(rec["D"]) / ref(v, g) - 1))
        if len(xs) >= 2:
            m, sd = float(np.mean(xs)), float(np.std(xs, ddof=1))
            P(f"  {'%g %s' % (g, v):>14s}: n {len(xs)} mean {m:+.2e} std {sd:.2e} t {m / (sd / np.sqrt(len(xs))):+.1f}   " + " ".join(f"{x:+.1e}" for x in xs))
    P("\n# CJQ: D's sensitivity to a planted error of q (the same chunk grid, so no realization noise): (D(q (1 + eps)) / D(q) - 1) / eps, rtol 1e-10")
    for g in (1000.0, 3000.0):
        d0 = sget(sc, g, "base", 1e-10, "crate_j")
        for pl, eps in (("crate_j_q13", 1e-13), ("crate_j_q12", 1e-12)):
            d1 = sget(sc, g, "base", 1e-10, pl)
            if d0 and d1:
                P(f"  gamma {g:g} eps {eps:g}: D moves {abs(d1['D'] / d0['D'] - 1):.2e}, sensitivity {(d1['D'] / d0['D'] - 1) / eps:+.3g}")
    P("\n# CJN: planted noise on the exact-J system (1000 base, rtol 1e-10, atol 1e-14): std of the signed gap over seeds 1 .. 4 (noise 0: the 8 realizations of CJE)")
    try:
        xs0, m0, s0 = cje_stats(sc, crate, 1000.0, "base", 1e-10, 1e-14)
        P(f"  amplitude 0: std {s0:.2e} (mean {m0:+.2e})")
    except TypeError:
        pass
    import mpmath as mp2
    for kind, u in CJN_NOISE:
        xs = []
        for sd in (1, 2, 3, 4):
            rec = sget(sc, 1000.0, "base", 1e-10, "crate_j", noise=(u if kind == "noise" else 0.0), seed=sd, row=(u if kind == "row" else 0.0))
            if rec:
                xs.append(float(mp2.mpf(rec["D"]) / ref("base", 1000.0) - 1))
        if len(xs) >= 2:
            P(f"  {'per-entry' if kind == 'noise' else 'row-max'} {u:g} ulp: std {float(np.std(xs, ddof=1)):.2e}, mean {float(np.mean(xs)):+.2e}, n {len(xs)}: " + " ".join(f"{x:+.1e}" for x in xs))
    try:
        st, lines = verdicts(sc, crate, plc)
        P("\n# verdicts by the declared rules")
        for x in lines:
            P("  " + x)
        P(f"  cause: {name_cause(st)}   ({st})")
    except (TypeError, KeyError) as e:
        P(f"\n# verdicts: not computed, a case is missing ({type(e).__name__}: {e})")


# ---------------------------------------------------------------------------------------------------------------
# the rounding error of the generated J in f64: J_and_h at the inputs the integrator gives it, against the same source at 60 digits
# ---------------------------------------------------------------------------------------------------------------
def run_jround(args):
    """for each gamma: over `n` radii in [0.5, r_m] and the 36 entries of J (l = 5, scipy's star): |J_f64 - J_60digits| / |J_60digits| in units of 2^-53,
    rms and max over the entries that are not exactly zero, the worst entry, and the same error relative to the largest entry of its row"""
    import mpmath as mp
    import taylor_polar as TP
    from polar_matrix_generated import J_and_h
    mp.mp.dps = 60
    f = TP.mp_J()
    st = scipy_star()
    l = 5
    LL = l * (l + 1)
    import background as B
    for g in args.gammas:
        ulps, rowrel, worst = [], [], (0.0, None)
        for r in np.linspace(0.5, RM["phi"], args.n):
            al, a, ph, u = (float(x[0]) for x in st.bg(np.array([r])))
            Jf, _ = J_and_h(r, al, a, ph, u, OMEGA, EPS, g, LL, B.LAM, B.MU)
            Jm, _ = f(mp.mpf(r), mp.mpf(al), mp.mpf(a), mp.mpf(ph), mp.mpf(u), mp.mpf(OMEGA), mp.mpf(EPS), mp.mpf(g), mp.mpf(LL), mp.mpf(B.LAM), mp.mpf(B.MU))
            for i in range(6):
                rmax = max(abs(Jm[i, j]) for j in range(6))
                for j in range(6):
                    if Jm[i, j] == 0:
                        continue
                    e = float(abs(mp.mpf(float(Jf[i, j])) - Jm[i, j]) / abs(Jm[i, j])) / 2.0 ** -53
                    ulps.append(e)
                    rowrel.append(float(abs(mp.mpf(float(Jf[i, j])) - Jm[i, j]) / rmax) / 2.0 ** -53)
                    if e > worst[0]:
                        worst = (e, (round(float(r), 3), i, j))
        ulps, rowrel = np.array(ulps), np.array(rowrel)
        rec = dict(cmd="jround", gamma=g, l=l, radii=args.n, entries=int(ulps.size), rms_ulp=float(np.sqrt(np.mean(ulps ** 2))), max_ulp=float(ulps.max()),
                   rms_ulp_of_row_max=float(np.sqrt(np.mean(rowrel ** 2))), max_ulp_of_row_max=float(rowrel.max()), worst_entry=worst[1])
        print(json.dumps(rec), flush=True)


# ---------------------------------------------------------------------------------------------------------------
# the planes themselves: scipy's two orthonormal 3-planes at r_m against the crate's (double-double, `rows planes=1`)
# ---------------------------------------------------------------------------------------------------------------
def crate_planes(l, gamma, variant):
    """the crate's orthonormal interior and exterior 3-planes at r_m as float64 (6 x 3 each), from the rows command with planes=1"""
    import subprocess
    import taylor_polar as TP
    args = [TP.BIN, "rows", f"l={l}", "lane=dd", f"variants={variant}", f"gammas={gamma!r}", "planes=1"] + [f"{k}={v}" for k, v in TP.star_kw().items()]
    p = subprocess.run(["nice", "-n", "10"] + args, capture_output=True, text=True, env=dict(os.environ, RAYON_NUM_THREADS="2"), cwd=HERE)
    if p.returncode:
        raise RuntimeError(p.stderr[-400:])
    for line in p.stdout.splitlines():
        if line.startswith("{"):
            o = json.loads(line)
            if o["cmd"] == "planes":
                f = lambda m: np.array([[float(x) for x in c] for c in m]).T
                return f(o["y"]), f(o["z"])
    raise RuntimeError("no planes line")


def sin_max(A, B):
    """sine of the largest principal angle between the column spaces of A and B (equal dimensions, A orthonormal columns)"""
    Qa, _ = np.linalg.qr(A)
    Qb, _ = np.linalg.qr(B)
    R = Qb - Qa @ (Qa.T @ Qb)
    return float(np.linalg.svd(R, compute_uv=False)[0])


def split_exterior(Z):
    """the exterior plane = span{(m, 0), (0, S)}: the metric direction (2-vector, from the rank-1 block Z[:2]) and the scalar plane (4 x 2, from Z[2:])"""
    u, sv, _ = np.linalg.svd(Z[:2, :], full_matrices=False)
    us, ss, _ = np.linalg.svd(Z[2:, :], full_matrices=False)
    return u[:, 0], us[:, :2], sv, ss


def run_planes(args):
    DP_plant = args.plant
    for g in args.gammas:
        yc, zc = crate_planes(args.l, g, args.variant)
        mc, Sc, _, _ = split_exterior(zc)
        for e in args.extra_chunks:
            t = time.time()
            pp = build(args.l, args.variant, DP_plant, args.rtol, args.steps, args.atol, e, None, 0.0, 0, 0.0)
            D = pp.D(g)
            ys, zs = pp.planes
            ms, Ss, _, _ = split_exterior(zs)
            ang_m = float(abs(np.sqrt(max(0.0, 1.0 - (ms @ mc) ** 2))))
            rec = dict(gamma=g, variant=args.variant, plant=DP_plant, rtol=args.rtol, atol=args.atol, extra_chunks=e, D=float(D),
                       eps_y=sin_max(ys, yc), eps_z=sin_max(zs, zc), eps_metric=ang_m, eps_scalar=sin_max(Ss, Sc),
                       sines=pp.sines(), wall=time.time() - t, host=os.uname().nodename)
            print(json.dumps(rec), flush=True)
            with open(args.out, "a") as fp:
                fp.write(json.dumps(rec) + "\n")


# ---------------------------------------------------------------------------------------------------------------
# #271: the floor A (gamma / 1000)^2 of scipy's D at (5, 6000) and (6, 12000)
#     floor-cplanes   the crate's D and planes at r_m for one (l, gamma, ensemble), once
#     floor-run       one realization (extra chunks e) of an ensemble on the exact-J system: D, the signed gap's input, the planes against the crate's
#     floor-check     the controls (planted ensembles, the stored #196 data) and the checks on the realizations, each with a --mutate=
# ---------------------------------------------------------------------------------------------------------------
FL = dict(
    CELLS=[(5, 6000.0), (6, 12000.0)], N=8, FACTOR=3.0, NSTD=3.0, EXPO=2.0, ANCHOR_G=1000.0,
    A={"base": 1.5e-10, "phi": 4.4e-10, "tol": 1.5e-10},                  # #196's A at gamma = 1000 (rtol 1e-13 planes); the rtol 1e-12 ensemble uses base's
    A_TOL=0.1,                                                            # the declared A within 10% of eps_Y / sin(theta_min) recomputed from the I196 files
    ENS={"base": ("base", 1e-10, "base"), "phi": ("phi", 1e-10, "phi"), "tol": ("base", 1e-12, "tol")},   # name: (scipy variant, rtol, crate row variant)
    MIN_N=4, ATOL=1e-14, IDD_BAR=1e-6, REF_BAR=1e-20, CJ_RMS_ULP=10.0, CJ_MAX_ULP=100.0,
    STAT_TABLE={(1000.0, "base", 1e-10, 1e-14): ("-1.2e-10", "3.0e-10"), (1000.0, "base", 1e-13, 1e-14): ("+8.2e-11", "1.6e-10"),
                (1000.0, "base", 1e-13, 1e-17): ("-3.4e-11", "3.5e-10"), (1000.0, "phi", 1e-10, 1e-14): ("-4.7e-10", "6.5e-10"),
                (1000.0, "phi", 1e-13, 1e-14): ("+3.0e-10", "5.8e-10"), (1000.0, "phi", 1e-13, 1e-17): ("+2.3e-10", "5.1e-10"),
                (3000.0, "base", 1e-10, 1e-14): ("-6.1e-10", "2.9e-09"), (3000.0, "base", 1e-13, 1e-14): ("-1.3e-09", "4.6e-10"),
                (3000.0, "base", 1e-13, 1e-17): ("-1.6e-09", "6.1e-10")},   # taylor_drift.md, "The exact-J ensembles" (mean, std), 2 digits
)
FMUT = None


def fl_pred(g, name, mutated=True):
    """A (gamma / 1000)^2; the same A at every l"""
    expo = 1.0 if (mutated and FMUT == "gamma_exp1") else FL["EXPO"]
    return FL["A"][name] * (g / FL["ANCHOR_G"]) ** expo


def fl_stats(gaps):
    x = np.asarray(gaps, dtype=float)
    return dict(n=len(x), mean=float(x.mean()), std=float(x.std(ddof=0 if FMUT == "stat_ddof0" else 1)), rms=float(np.sqrt(np.mean(x ** 2))))


def fl_within(x, ref):
    """x / ref in [1 / factor, factor]"""
    f = 10.0 if FMUT == "factor10" else FL["FACTOR"]
    r = x / ref
    return r, (1.0 / f <= r <= f)


def fl_zscore(v, mean, std):
    n = 10.0 if FMUT == "nstd10" else FL["NSTD"]
    z = (v - mean) / std
    return z, abs(z) <= n


def fl_raw_ref(crate_dir, l, name, g):
    import mpmath as mp
    mp.mp.dps = 60
    fn = os.path.join(crate_dir, f"rows_l{l}_dd.jsonl")
    for line in open(fn):
        if line.startswith("{"):
            o = json.loads(line)
            if o["cmd"] == "row" and o["lane"] == "dd" and o["variant"] == name and o["gamma"] == g:
                return mp.mpf(o["d"])
    raise KeyError((l, name, g))


def fl_stored_114(raw, l, g):
    """#114's stored scipy D at (l, g) from I114-win: {'base': D, 'tol': D, 'phi': D}"""
    out = {}
    names = {v[0]: k for k, v in STORED.items()}
    for line in open(os.path.join(raw, "I114-win", f"convergence_l{l}_w0.7603.partial.csv")):
        if line.startswith("["):
            k, gg, v, _ = json.loads(line)
            if gg == g and isinstance(v, float) and k in names:
                out[names[k]] = v
    return out


def fl_anchor(raw):
    """from the I196 files: per ensemble name, the median eps_Y and the median smallest sine of the four chunk grids at (5, 1000), rtol 1e-13, and A = their ratio"""
    out = {}
    base = os.path.join(raw, "I196-mac", "jsonl")
    src = {"base": ("planes_CF.jsonl", 1000.0), "phi": ("planes_1000phi.jsonl", 1000.0)}
    if FMUT == "anchor_shift":
        src = {"base": ("planes_3000.jsonl", 3000.0), "phi": ("planes_1000phi.jsonl", 1000.0)}
    for name, (fn, g) in src.items():
        rs = [json.loads(l) for l in open(os.path.join(base, fn)) if l.startswith("{")]
        rs = [r for r in rs if r["plant"] == "crate_j" and r["gamma"] == g and r["variant"] == name]
        ey, sm = float(np.median([r["eps_y"] for r in rs])), float(np.median([min(r["sines"]) for r in rs]))
        out[name] = dict(eps=ey, sin=sm, A=ey / sm, g=g, n=len(rs))
    out["tol"] = out["base"]
    return out


def fl_i196_ensemble(raw, g, v, rtol, atol):
    """the 8 signed gaps of #196's CJE at (5, g, v, rtol, atol), against the crate's dd D of I196-mac"""
    import mpmath as mp
    mp.mp.dps = 60
    d = os.path.join(raw, "I196-mac", "jsonl")
    ref = fl_raw_ref(d, 5, v, g)
    recs = {}
    for line in open(os.path.join(d, "scipy_CJE.jsonl")):
        if line.startswith("{"):
            o = json.loads(line)
            if o["status"] == "done" and (o["gamma"], o["variant"], o["rtol"], o["atol"]) == (g, v, rtol, atol):
                recs[o["extra_chunks"]] = o
    return [float(mp.mpf(recs[e]["D"]) / ref - 1) for e in sorted(recs)], [recs[e] for e in sorted(recs)]


def fl_planted(anchor, scale=1.0, cells=None):
    """planted ensembles with the answer known: for each (l, gamma, name) the 8 signed gaps scale * A (gamma/1000)^2 * z, z a fixed vector of
    mean 0 and rms 1 (so the rms is exactly scale * prediction), eps_Y and sin(theta_min) at their predicted values with 5% spread"""
    z = np.random.default_rng(271).standard_normal(FL["N"])
    z = z - z.mean()
    z = z / np.sqrt(np.mean(z ** 2))
    out = {}
    for (l, g) in (cells or FL["CELLS"]):
        for name in FL["ENS"]:
            an = anchor[name]
            out[(l, g, name)] = dict(gaps=list(scale * fl_pred(g, name, False) * z), eps=list(an["eps"] * (g / FL["ANCHOR_G"]) * (1 + 0.05 * z)),
                                     sin=list(an["sin"] * (FL["ANCHOR_G"] / g) * (1 + 0.05 * z)), stored=None, n_distinct=FL["N"])
    return out


def fl_checks(ens, anchor, prefix, planted_stored_z=None):
    """the checks PRED, STORED, EPS, SIN on {(l, g, name): dict(gaps, eps, sin, stored)}; returns the rows for the table"""
    rows = []
    for key in sorted(ens):
        l, g, name = key
        e = ens[key]
        st = fl_stats(e["gaps"])
        pr = fl_pred(g, name)
        ratio, ok_pred = fl_within(st["rms"], pr)
        row = dict(key=key, st=st, pred=pr, ratio=ratio, ok_pred=ok_pred, gaps=list(e["gaps"]), eps_all=list(e.get("eps") or []))
        if e.get("stored") is not None:
            z, ok_s = fl_zscore(e["stored"], st["mean"], st["std"])
            row.update(stored=e["stored"], z=z, ok_stored=ok_s, z_pred=e["stored"] / pr)
        em = float(np.median(e["eps"])) if e.get("eps") else None
        sm = float(np.median(e["sin"])) if e.get("sin") else None
        if em is not None and name in anchor:
            ep = anchor[name]["eps"] * ((1.0 if FMUT == "epsy_const" else g / FL["ANCHOR_G"]))
            row.update(eps=em, eps_pred=ep, eps_ratio=fl_within(em, ep)[0], ok_eps=fl_within(em, ep)[1])
            sp = anchor[name]["sin"] * (1.0 if FMUT == "sin_nogamma" else FL["ANCHOR_G"] / g)
            row.update(sin=sm, sin_pred=sp, sin_ratio=fl_within(sm, sp)[0], ok_sin=fl_within(sm, sp)[1])
        rows.append(row)
    return rows


def fl_verdict_rows(rows):
    """the rows that get a verdict: ensembles of at least MIN_N realizations (A1: no verdict below 4); the others are listed"""
    k = 1 if FMUT == "min_n1" else FL["MIN_N"]
    return [r for r in rows if r["st"]["n"] >= k], [r["key"] for r in rows if r["st"]["n"] < k]


def fl_complete(counts, distinct):
    """every ensemble has FL N realizations and they are pairwise different"""
    n = FL["N"]
    bad = {k: (c, distinct[k]) for k, c in counts.items() if c - (1 if FMUT == "drop_real" else 0) < n}
    dup = {k: v for k, v in distinct.items() if v - (1 if FMUT == "dup_real" else 0) < counts[k]}
    return bad, dup


def fl_idd(recs):
    """|D| = product of the three sines of the principal angles between the planes (the planes are orthonormal): worst relative difference"""
    w = 0.0
    for r in recs:
        s = list(r["sines"])
        if FMUT == "idd_drop":
            s = sorted(s)[1:]
        w = max(w, abs(abs(r["D"]) / float(np.prod(s)) - 1.0))
    return w


def fl_load(d):
    """{(l, gamma, name): {e: record}} of the floor_*.jsonl files in d"""
    import glob
    out = {}
    for fn in sorted(glob.glob(os.path.join(d, "floor_*.jsonl"))):
        for line in open(fn):
            if line.startswith("{"):
                o = json.loads(line)
                if o.get("status") == "done":
                    out.setdefault((o["l"], o["gamma"], o["name"]), {})[o["extra_chunks"]] = o
    return out


def fl_real(dat, raw, crate_dir):
    """the realizations as planted-like ensembles: gaps against the crate's dd row of the same variant, eps_Y, smallest sines, #114's stored gap"""
    import mpmath as mp
    mp.mp.dps = 60
    out = {}
    for (l, g, name), recs in sorted(dat.items()):
        ref = fl_raw_ref(crate_dir, l, FL["ENS"][name][2], g)
        es = sorted(recs)
        gaps = [float(mp.mpf(recs[e]["D"]) / ref - 1) for e in es]
        e = dict(gaps=gaps, eps=[recs[e]["eps_y"] for e in es], sin=[min(recs[e]["sines"]) for e in es], stored=None,
                 n_distinct=len({recs[e]["D"] for e in es}), recs=[recs[e] for e in es])
        if (l, g) in FL["CELLS"]:
            st114 = fl_stored_114(raw, l, g)
            if name in st114:
                e["stored"] = float(mp.mpf(st114[name]) / ref - 1)
        out[(l, g, name)] = e
    return out


def fl_print_rows(rows):
    for r in rows:
        l, g, name = r["key"]
        s = r["st"]
        line = (f"  ({l}, {g:g}, {name}) n={s['n']} mean {fmt(s['mean'])} std {fmt(s['std'])} rms {fmt(s['rms'])} pred {fmt(r['pred'])} rms/pred {r['ratio']:.2f}")
        if "stored" in r:
            line += f" | #114 stored gap {r['stored']:+.3e} z {r['z']:+.2f} (stored / pred {r['z_pred']:+.2f})"
        if "eps" in r:
            line += f" | median eps_Y {fmt(r['eps'])} (pred {fmt(r['eps_pred'])}, {r['eps_ratio']:.2f}) sin_min {fmt(r['sin'])} (pred {fmt(r['sin_pred'])}, {r['sin_ratio']:.2f})"
        print(line)
        if "gaps" in r:
            print("    signed gaps: " + " ".join(f"{x:+.3e}" for x in r["gaps"]) + " | eps_Y: " + " ".join(f"{x:.2e}" for x in r["eps_all"]))


def check_CJ_l(steps, jt, l, gammas):
    """check_CJ at l and the gammas given (J = J0 + s^2 J1: the table is exact in s^2, the gammas are the cells')"""
    import mpmath as mp
    import taylor_polar as TP
    mp.mp.dps = 60
    f = TP.mp_J()
    cj = CrateJ(jt)
    cj.shift_end = FMUT == "cj_shift"
    radii = CRIT["CS_RADII"]
    sv = TP.star_values(TP.star_kw(), radii)
    LL = l * (l + 1)
    import background as B
    e_tab = []
    for g in gammas:
        for r in radii:
            o = sv[r]
            Jm, _ = f(mp.mpf(r), mp.mpf(o["alpha"]), mp.mpf(o["a"]), mp.mpf(o["phi0"]), mp.mpf(o["u"]), mp.mpf(OMEGA), mp.mpf(EPS), mp.mpf(g), mp.mpf(LL), mp.mpf(B.LAM), mp.mpf(B.MU))
            Jt = cj.J(r, g)
            for i in range(6):
                for j in range(6):
                    if Jm[i, j] != 0:
                        e_tab.append(float(abs(mp.mpf(float(Jt[i, j])) - Jm[i, j]) / abs(Jm[i, j])) / 2.0 ** -53)
    e_tab = np.array(e_tab)
    rms, mx = float(np.sqrt(np.mean(e_tab ** 2))), float(e_tab.max())
    report(f"CJ{l}", rms <= FL["CJ_RMS_ULP"] and mx <= FL["CJ_MAX_ULP"],
           f"the crate's l = {l} J tables in f64 against the generated J at 60 digits on the exact star, {e_tab.size} entries (12 radii, gamma {', '.join(f'{g:g}' for g in gammas)}): "
           f"rms {rms:.2f} ulp, max {mx:.1f} ulp (bars {FL['CJ_RMS_ULP']:g}, {FL['CJ_MAX_ULP']:g})")


def crate_planes_full(l, gamma, variant):
    """crate_planes plus the crate's D row (string) of the same call"""
    import subprocess
    import taylor_polar as TP
    args = [TP.BIN, "rows", f"l={l}", "lane=dd", f"variants={variant}", f"gammas={gamma!r}", "planes=1"] + [f"{k}={v}" for k, v in TP.star_kw().items()]
    p = subprocess.run(["nice", "-n", "10"] + args, capture_output=True, text=True, env=dict(os.environ, RAYON_NUM_THREADS="2"), cwd=HERE)
    if p.returncode:
        raise RuntimeError(p.stderr[-400:])
    d, pl = None, None
    for line in p.stdout.splitlines():
        if line.startswith("{"):
            o = json.loads(line)
            if o["cmd"] == "row":
                d = o["d"]
            if o["cmd"] == "planes":
                pl = o
    if d is None or pl is None:
        raise RuntimeError("no row or planes line")
    return d, pl["y"], pl["z"]


def fl_cp_path(d, l, g, name):
    return os.path.join(d, f"cplanes_l{l}_g{g:g}_{name}.json")


def run_floor_cplanes(args):
    t = time.time()
    d, y, z = crate_planes_full(args.l, args.gamma, FL["ENS"][args.name][2])
    with open(fl_cp_path(args.out_dir, args.l, args.gamma, args.name), "w") as fp:
        json.dump(dict(l=args.l, gamma=args.gamma, name=args.name, d=d, y=y, z=z, wall=time.time() - t, host=os.uname().nodename), fp)
    print(f"cplanes ({args.l}, {args.gamma:g}, {args.name}): D {d}  {time.time() - t:.0f} s", flush=True)


def run_floor(args):
    """one realization: the exact-J system (crate star, M_ext, J tables), rtol of the ensemble, atol 1e-14, chunk grid of PolarProblem's plus e"""
    out = os.path.join(args.out_dir, f"floor_l{args.l}_g{args.gamma:g}_{args.name}_e{args.extra_chunks}.jsonl")
    if os.path.exists(out):
        print("exists", out)
        return
    if getattr(args, "record_blas", False):
        with open(out[:-len(".jsonl")] + ".blas.json", "w") as fp:
            json.dump(dict(bl_info(), l=args.l, gamma=args.gamma, name=args.name, extra_chunks=args.extra_chunks, written=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())), fp)
    variant, rtol, _ = FL["ENS"][args.name]
    cp = json.load(open(fl_cp_path(args.out_dir, args.l, args.gamma, args.name)))
    f = lambda m: np.array([[float(x) for x in c] for c in m]).T
    yc, zc = f(cp["y"]), f(cp["z"])
    mc, Sc, _, _ = split_exterior(zc)
    signal.signal(signal.SIGALRM, _alarm)
    rec = dict(l=args.l, gamma=args.gamma, name=args.name, variant=variant, rtol=rtol, atol=FL["ATOL"], extra_chunks=args.extra_chunks, plant="crate_j",
               host=os.uname().nodename, load=os.getloadavg()[0], crate_D=cp["d"])
    t0 = time.time()
    try:
        signal.alarm(int(args.max_seconds))
        pp = build(args.l, variant, "crate_j", rtol, args.steps, FL["ATOL"], args.extra_chunks, None, 0.0, 0, 0.0)
        t1 = time.time()
        D = pp.D(args.gamma)
        signal.alarm(0)
        ys, zs = pp.planes
        ms, Ss, _, _ = split_exterior(zs)
        rec.update(status="done", D=float(D), sines=pp.sines(), rm=float(pp.rm), eps_y=sin_max(ys, yc), eps_z=sin_max(zs, zc),
                   eps_metric=float(abs(np.sqrt(max(0.0, 1.0 - (ms @ mc) ** 2)))), eps_scalar=sin_max(Ss, Sc), wall=time.time() - t1, t_setup=t1 - t0)
    except Stopped:
        rec.update(status="stopped", wall=time.time() - t0, note=f"not finished in {args.max_seconds} s")
    print(json.dumps(rec), flush=True)
    with open(out, "w") as fp:
        fp.write(json.dumps(rec) + "\n")


def run_floor_check(args):
    global FMUT
    FMUT = args.mutate
    import mpmath as mp
    mp.mp.dps = 60
    raw, crate_dir = args.raw, args.crate_dir or os.path.join(args.raw, "I187-mac", "jsonl")
    only = set(args.only.split(",")) if args.only else None
    want = lambda n: only is None or n in only
    anchor = fl_anchor(raw)
    print("ANCHOR (I196, five-digit): " + "; ".join(f"{n}: eps_Y {a['eps']:.3e} sin_min {a['sin']:.3e} A {a['A']:.3e} (n {a['n']}, gamma {a['g']:g})" for n, a in anchor.items() if n != "tol"))
    # controls: nothing here reads a realization of the cells
    if want("C_ANCHOR"):
        worst = max(abs(anchor[n]["A"] / FL["A"][n] - 1.0) for n in ("base", "phi"))
        report("C_ANCHOR", worst <= FL["A_TOL"], f"the declared A (1.5e-10, 4.4e-10) against eps_Y / sin(theta_min) recomputed from the I196 planes files: worst {worst:.1%} (bar {FL['A_TOL']:.0%})")
    if want("C_STAT"):
        bad, rows = [], []
        for key, (m_exp, s_exp) in FL["STAT_TABLE"].items():
            gp, _ = fl_i196_ensemble(raw, *key)
            st = fl_stats(gp)
            for what, v, exp in (("mean", st["mean"], m_exp), ("std", st["std"], s_exp)):
                unit = 10.0 ** (int(exp.split("e")[1]) - 1)       # one unit of the note's last printed digit
                if abs(v - float(exp)) > unit:
                    bad.append((key, what, f"{v:.3e}", exp))
                elif abs(v - float(exp)) > 0.5 * unit:
                    rows.append(f"{key[:2]} rtol {key[2]:g} {what} {v:.3e} against the note's {exp} (rounding)")
        report("C_STAT", not bad, "the mean and std of the stored I196 CJE ensembles reproduce the 9 pairs of taylor_drift.md within one unit of the note's last digit" + (f"; differ: {bad}" if bad else "")
               + (f"; beyond half a unit: {'; '.join(rows)}" if rows else ""))
    if want("C_PRED"):
        pl = fl_planted(anchor)
        rows = fl_checks(pl, anchor, "PL")
        ok_pass = all(r["ok_pred"] for r in rows)
        wrong = {}
        for sc in (1.0 / 6.0, 4.0, 1.0 / 4.0):
            wrong[sc] = [r["ok_pred"] for r in fl_checks(fl_planted(anchor, scale=sc), anchor, "PL")]
        det = all(not any(v) for v in wrong.values())
        edge = {}
        for sc in (2.9, 1 / 2.9, 3.1, 1 / 3.1):
            edge[sc] = [r["ok_pred"] for r in fl_checks(fl_planted(anchor, scale=sc, cells=[FL["CELLS"][0]]), anchor, "PL")]
        edge_ok = all(all(edge[s]) for s in (2.9, 1 / 2.9)) and all(not any(edge[s]) for s in (3.1, 1 / 3.1))
        short = fl_planted(anchor, scale=4.0, cells=[FL["CELLS"][0]])
        for k in short:
            short[k]["gaps"] = short[k]["gaps"][:3]
        vr, nov = fl_verdict_rows(fl_checks(short, anchor, "PL"))
        short_ok = (not vr) and len(nov) == len(short)
        report("C_PRED", ok_pass and short_ok and det and edge_ok, f"planted ensembles (rms = scale x prediction): scale 1 passes all {len(rows)} rows ({ok_pass}); scales 1/6 (linear in gamma), 4 and 1/4 are all rejected ({det}); "
               f"the edge scales 2.9 and 1/2.9 pass, 3.1 and 1/3.1 fail ({edge_ok}); an ensemble of 3 realizations at scale 4 gets no verdict ({short_ok})")
        # the test's power over the exponent: the rms window [1/3, 3] x A (gamma/1000)^p
        for (l, g) in FL["CELLS"]:
            w = math.log(FL["FACTOR"]) / math.log(g / FL["ANCHOR_G"])
            print(f"  power: at gamma = {g:g} a rms from a different exponent p passes while |p - 2| <= {w:.2f}")
    if want("C_STORED"):
        z = np.random.default_rng(271).standard_normal(FL["N"])
        z = z - z.mean()
        z = z / np.sqrt(np.mean(z ** 2))
        res = {}
        for zs in (0.0, 2.9, -2.9, 3.1, -3.1):
            m, s = 1e-9, 1e-8
            res[zs] = fl_zscore(m + zs * s, m, s)[1]
        ok = res[0.0] and res[2.9] and res[-2.9] and (not res[3.1]) and (not res[-3.1])
        report("C_STORED", ok, f"a planted stored value at z = 0, +2.9, -2.9 within 3 std ({res[0.0]}, {res[2.9]}, {res[-2.9]}), at +3.1, -3.1 beyond ({not res[3.1]}, {not res[-3.1]})")
    if want("C_SCALE"):
        pl = fl_planted(anchor)
        rows = fl_checks(pl, anchor, "PL")
        ok_p = all(r["ok_eps"] and r["ok_sin"] for r in rows)
        lin = fl_checks(fl_planted(anchor), anchor, "PL")
        bad = fl_planted(anchor)
        for k in bad:
            bad[k]["eps"] = [x / 6.0 for x in bad[k]["eps"]]
            bad[k]["sin"] = [x * 6.0 for x in bad[k]["sin"]]
        rows_bad = fl_checks(bad, anchor, "PL")
        det = all((not r["ok_eps"]) and (not r["ok_sin"]) for r in rows_bad)
        report("C_SCALE", ok_p and det, f"planted eps_Y and sin(theta_min) at the predicted scaling pass EPS and SIN in all {len(rows)} rows ({ok_p}); planted eps_Y / 6 and sin x 6 are rejected ({det})")
    if want("C_COMPLETE"):
        cnt = {k: FL["N"] for k in fl_planted(anchor)}
        dis = dict(cnt)
        bad, dup = fl_complete(cnt, dis)
        report("C_COMPLETE", not bad and not dup, f"a synthetic complete set ({len(cnt)} ensembles of {FL['N']} distinct realizations) is complete" + (f"; short {bad}, repeated {dup}" if bad or dup else ""))
    if want("C_IDD"):
        _, recs = fl_i196_ensemble(raw, 1000.0, "base", 1e-10, 1e-14)
        _, recs3 = fl_i196_ensemble(raw, 3000.0, "base", 1e-10, 1e-14)
        w = fl_idd(recs + recs3)
        report("C_IDD", w <= FL["IDD_BAR"], f"|D| equals the product of the three sines on the {len(recs + recs3)} stored I196 CJE records at (5, 1000) and (5, 3000), rtol 1e-10: worst {w:.1e} (bar {FL['IDD_BAR']:.0e})")
    if want("C_REF"):
        worst, rows = 0.0, []
        for (l, g) in FL["CELLS"]:
            d = fl_raw_ref(crate_dir, l, "base", g)
            if FMUT == "ref_tol":
                alt = fl_raw_ref(crate_dir, l, "tol", g)
            else:
                alt = None
                fn = os.path.join(crate_dir, f"rows_l{l}_dd_o24.jsonl")
                for line in open(fn):
                    if line.startswith("{"):
                        o = json.loads(line)
                        if o["cmd"] == "row" and o["variant"] == "o24" and o["gamma"] == g:
                            alt = mp.mpf(o["d"])
            e = float(abs(d / alt - 1))
            worst = max(worst, e)
            rows.append(f"({l}, {g:g}) {fmt(e)}")
        report("C_REF", worst <= FL["REF_BAR"], f"the crate's dd D (order 30, tol 1.2e-30) against order 24 at 1e-22, I187-mac rows: worst {fmt(worst)} (bar {FL['REF_BAR']:.0e}); " + "; ".join(rows))
    if want("C_CJ") and args.jtable5 and args.jtable6:
        check_CJ_l(args.steps, args.jtable5, 5, [6000.0])
        check_CJ_l(args.steps, args.jtable6, 6, [12000.0])
    # real data
    dat = fl_load(args.dir)
    real = fl_real(dat, raw, crate_dir) if dat else {}
    cells = {k: v for k, v in real.items() if (k[0], k[1]) in FL["CELLS"]}
    if want("COMPLETE"):
        need = {(l, g, n): FL["N"] for (l, g) in FL["CELLS"] for n in FL["ENS"]}
        cnt = {k: len(dat.get(k, {})) for k in need}
        dis = {k: (real[k]["n_distinct"] if k in real else 0) for k in need}
        bad, dup = fl_complete(cnt, dis)
        report("COMPLETE", not bad and not dup, f"{sum(cnt.values())} of {sum(need.values())} realizations present and finished: " + ", ".join(f"({k[0]}, {k[1]:g}, {k[2]}) {c}" for k, c in cnt.items())
               + (f"; short {sorted(bad)}" if bad else "") + (f"; repeated D in {sorted(dup)}" if dup else ""))
    if cells:
        rows = fl_checks(cells, anchor, "R")
        fl_print_rows(rows)
        allrecs = [r for e in cells.values() for r in e["recs"]]
        if want("IDD"):
            w = fl_idd(allrecs)
            report("IDD", w <= FL["IDD_BAR"], f"|D| equals the product of the three sines on all {len(allrecs)} realizations of the cells: worst {w:.1e} (bar {FL['IDD_BAR']:.0e})")
        vrows, nov = fl_verdict_rows(rows)
        if nov:
            print(f"  no verdict (fewer than {FL['MIN_N']} realizations): " + ", ".join(f"({k[0]}, {k[1]:g}, {k[2]}) n={len(dat[k])}" for k in nov))
        if want("PRED"):
            bad = [r["key"] for r in vrows if not r["ok_pred"]]
            report("PRED", (not bad) if vrows else None, "rms of the signed gap within a factor 3 of A (gamma / 1000)^2 in every ensemble with a verdict: " + "; ".join(f"({r['key'][0]}, {r['key'][1]:g}, {r['key'][2]}) {r['ratio']:.2f}" for r in vrows) + (f"; outside: {bad}" if bad else ""))
        if want("STORED"):
            sr = [r for r in vrows if "stored" in r]
            bad = [r["key"] for r in sr if not r["ok_stored"]]
            report("STORED", ((not bad) if sr else None), "#114's stored gap within 3 std of the ensemble mean: " + "; ".join(f"({r['key'][0]}, {r['key'][1]:g}, {r['key'][2]}) z {r['z']:+.2f}" for r in sr) + (f"; beyond: {bad}" if bad else ""))
        if want("EPS"):
            er = [r for r in vrows if "eps" in r and r["key"][2] != "tol"]
            bad = [r["key"] for r in er if not r["ok_eps"]]
            report("EPS", not bad, "median eps_Y within a factor 3 of eps_Y(1000) gamma / 1000: " + "; ".join(f"({r['key'][0]}, {r['key'][1]:g}, {r['key'][2]}) {r['eps_ratio']:.2f}" for r in er) + (f"; outside: {bad}" if bad else ""))
        if want("SIN"):
            er = [r for r in vrows if "sin" in r and r["key"][2] != "tol"]
            bad = [r["key"] for r in er if not r["ok_sin"]]
            report("SIN", not bad, "median smallest sine within a factor 3 of sin(1000) 1000 / gamma: " + "; ".join(f"({r['key'][0]}, {r['key'][1]:g}, {r['key'][2]}) {r['sin_ratio']:.2f}" for r in er) + (f"; outside: {bad}" if bad else ""))
    if want("REPRO") and (5, 1000.0, "base") in real:
        e = real[(5, 1000.0, "base")]
        g196, _ = fl_i196_ensemble(raw, 1000.0, "base", 1e-10, 1e-14)
        gh = [x * (10.0 if FMUT == "repro_scale" else 1.0) for x in e["gaps"]]
        s1, s2 = fl_stats(gh), fl_stats(g196)
        r_std, ok_std = fl_within(s1["std"], s2["std"])
        zd = (s1["mean"] - s2["mean"]) / math.sqrt(s1["std"] ** 2 / s1["n"] + s2["std"] ** 2 / s2["n"])
        ok_mean = abs(zd) <= FL["NSTD"]
        r_eps, ok_eps = fl_within(float(np.median(e["eps"])), anchor["base"]["eps"])
        report("REPRO", ok_std and ok_mean and ok_eps, f"(5, 1000, base, rtol 1e-10), {s1['n']} realizations here against #196's {s2['n']}: std {fmt(s1['std'])} against {fmt(s2['std'])} (ratio {r_std:.2f}), "
               f"means {fmt(s1['mean'])} against {fmt(s2['mean'])} (z {zd:+.2f}), median eps_Y {fmt(np.median(e['eps']))} against {fmt(anchor['base']['eps'])} (rtol 1e-13 there; ratio {r_eps:.2f})")
    # information, not a check: A recalibrated on the rms of #196's CJE at (5, 1000) and the same rtol
    for n in ("base", "phi"):
        gp, _ = fl_i196_ensemble(raw, 1000.0, n, 1e-10, 1e-14)
        print(f"INFO A_rms({n}) = rms of #196's CJE at (5, 1000), rtol 1e-10 = {fmt(fl_stats(gp)['rms'])} (declared A {FL['A'][n]:.1e}); the same rule with it:" +
              "".join(f" ({l}, {g:g}, {n}) {r['st']['rms'] / (fl_stats(gp)['rms'] * (g / 1000.0) ** 2):.2f}" for (l, g, nn), r in {k: dict(st=fl_stats(v['gaps'])) for k, v in cells.items()}.items() if nn == n))
    for k in sorted(cells):
        if k[2] != "tol" and len(cells[k]["gaps"]) >= FL["MIN_N"]:
            print(f"INFO A_eff ({k[0]}, {k[1]:g}, {k[2]}) = median eps_Y / median sin_min / (gamma / 1000)^2 = "
                  f"{np.median(cells[k]['eps']) / np.median(cells[k]['sin']) / (k[1] / 1000.0) ** 2:.2e} (declared A {FL['A'][k[2]]:.1e}; at (5, 1000) from #196 {anchor[k[2]]['A']:.2e})")
    for n in ("base", "phi"):
        if (5, 6000.0, n) in cells and len(cells[(5, 6000.0, n)]["gaps"]) >= FL["MIN_N"]:
            gp, _ = fl_i196_ensemble(raw, 1000.0, n, 1e-10, 1e-14)
            r1, r6 = fl_stats(gp)["rms"], fl_stats(cells[(5, 6000.0, n)]["gaps"])["rms"]
            print(f"INFO exponent at l = 5, {n}: rms {fmt(r6)} at 6000 against {fmt(r1)} at 1000 (I196's CJE, rtol 1e-10): p = {math.log(r6 / r1) / math.log(6.0):.2f} (the rule's window is p = 2 +- 0.61 about A)")
    npass = sum(1 for _, ok in RESULTS if ok is True)
    nfail = [n for n, ok in RESULTS if ok is False]
    nskip = [n for n, ok in RESULTS if ok is None]
    print(f"SUMMARY: {npass} passed, {len(nfail)} failed{(' (' + ', '.join(nfail) + ')') if nfail else ''}, {len(nskip)} skipped of {len(RESULTS)}" + (f"  [mutation {FMUT}]" if FMUT else ""))
    sys.exit(1 if nfail else 0)


# ---------------------------------------------------------------------------------------------------------------
# #686: A_6 at (l, gamma) = (6, 1000) and the exponent of the floor between 1000 and 12000
#     a6-check   the controls (planted ensembles, #271's stored ensembles, the rebuilt crate) and the checks on the new realizations, each with a --mutate=
#                (the realizations come from floor-cplanes and floor-run, unchanged)
# ---------------------------------------------------------------------------------------------------------------
A6 = dict(
    N=8, G0=1000.0, G1=12000.0, FACTOR_A=2.0, FACTOR_SIN=1.2, FACTOR_EPS=2.0, EXPO_BAR=0.30, BOOT=4000, SEED=686,
    PRED_A={"base": 1.84e-10, "phi": 2.71e-10}, PRED_RATIO={"base": 0.62, "phi": 0.33},
    PRED_SIN={"base": 6.88e-5, "phi": 3.42e-5}, PRED_EPS={"base": 1.25e-14, "phi": 9.2e-15}, PRED_TOL=0.03,
    DQUOTE={6: 2.76e-10, 5: 1.93e-10}, DQUOTE_TOL=0.01, BUILD_D=1e-20, BUILD_PLANE=1e-14, REPRO_D=3e-12, REPRO_EPS=2.0,
    STATS={(5, 6000.0, "base"): ("-9.4e-10", "1.48e-8", "1.39e-8"), (5, 6000.0, "phi"): ("+1.0e-8", "3.38e-8", "3.32e-8"),
           (6, 12000.0, "base"): ("-6.5e-9", "2.71e-8", "2.62e-8"), (6, 12000.0, "phi"): ("-1.8e-8", "3.78e-8", "3.95e-8")},   # taylor_drift.md, "#271", Results
)


def a6_within(x, ref, f):
    """x / ref in [1 / f, f]; the mutation factor10 widens every factor to 10"""
    f = 10.0 if FMUT == "factor10" else f
    r = x / ref
    return r, (1.0 / f <= r <= f)


def a6_gr():
    """the gamma ratio of the exponent; the mutation gamma_ratio6 reads 6 for 12"""
    return 6.0 if FMUT == "gamma_ratio6" else A6["G1"] / A6["G0"]


def a6_expo(r0, r1):
    return math.log(r1 / r0) / math.log(a6_gr())


def a6_load_cp(d, l, g, name):
    return json.load(open(fl_cp_path(d, l, g, name)))


def a6_ens(d, l, g, name):
    """the realizations (l, g, name) in d: gaps against the crate D of the cplanes file in d, eps_Y, smallest sines, D strings; None if there are none"""
    import mpmath as mp
    mp.mp.dps = 60
    dat = fl_load(d).get((l, g, name))
    if not dat:
        return None
    cp = a6_load_cp(d, l, g, name)
    ref = mp.mpf(cp["d"])
    es = sorted(dat)
    for e in es:
        if dat[e]["crate_D"] != cp["d"]:
            raise RuntimeError(f"crate_D of the record e={e} differs from the cplanes file at ({l}, {g}, {name})")
    return dict(es=es, gaps=[float(mp.mpf(dat[e]["D"]) / ref - 1) for e in es], eps=[dat[e]["eps_y"] for e in es], sin=[min(dat[e]["sines"]) for e in es],
                n_distinct=len({dat[e]["D"] for e in es}), recs=[dat[e] for e in es], ref=cp["d"])


def a6_A(eps, sin):
    return float(np.median(eps) / np.median(sin))


def a6_boot(fn, arrs, rng, B):
    """the values of fn(*[a[idx] for a in arrs]) over B resamples with replacement of the same indices"""
    n = len(arrs[0])
    out = np.empty(B)
    for b in range(B):
        i = rng.integers(0, n, n)
        out[b] = fn(*[np.asarray(a)[i] for a in arrs])
    return out


def a6_boot_A(eps, sin, B=None, seed=None):
    rng = np.random.default_rng(A6["SEED"] if seed is None else seed)
    v = a6_boot(a6_A, [eps, sin], rng, B or A6["BOOT"])
    return dict(sd=float(v.std(ddof=1)), lo=float(np.percentile(v, 16)), hi=float(np.percentile(v, 84)))


def a6_rms(g):
    g = np.asarray(g, dtype=float)
    return float(np.sqrt(np.mean(g ** 2)))


def a6_boot_p(g0, g1, B=None, seed=None):
    """bootstrap of p_rms: each ensemble resampled on its own"""
    rng = np.random.default_rng(A6["SEED"] if seed is None else seed)
    n0, n1 = len(g0), len(g1)
    a0, a1 = np.asarray(g0, dtype=float), np.asarray(g1, dtype=float)
    v = np.empty(B or A6["BOOT"])
    for b in range(len(v)):
        v[b] = a6_expo(a6_rms(a0[rng.integers(0, n0, n0)]), a6_rms(a1[rng.integers(0, n1, n1)]))
    return dict(sd=float(v.std(ddof=1)), lo=float(np.percentile(v, 16)), hi=float(np.percentile(v, 84)))


def a6_boot_pA(e0, e1, B=None, seed=None):
    """bootstrap of p_A: A_eff (not divided by (gamma / 1000)^2) of each ensemble, resampled on its own"""
    rng = np.random.default_rng(A6["SEED"] if seed is None else seed)
    v = np.empty(B or A6["BOOT"])
    n0, n1 = len(e0["eps"]), len(e1["eps"])
    for b in range(len(v)):
        i, j = rng.integers(0, n0, n0), rng.integers(0, n1, n1)
        v[b] = a6_expo(a6_A(np.asarray(e0["eps"])[i], np.asarray(e0["sin"])[i]), a6_A(np.asarray(e1["eps"])[j], np.asarray(e1["sin"])[j]))
    return dict(sd=float(v.std(ddof=1)), lo=float(np.percentile(v, 16)), hi=float(np.percentile(v, 84)))


def a6_exact_sd_median(x):
    """the exact SD of the median over all resamples with replacement of x (n = len(x)): sum over the compositions of n into n parts"""
    from math import factorial
    n = len(x)
    xs = np.sort(np.asarray(x, dtype=float))

    def comps(k, m):
        if k == 1:
            yield (m,)
            return
        for i in range(m + 1):
            for r in comps(k - 1, m - i):
                yield (i,) + r
    vals, pr = [], []
    for c in comps(n, n):
        pr.append(factorial(n) / np.prod([factorial(i) for i in c]) / n ** n)
        vals.append(np.median(np.repeat(xs, c)))
    vals, pr = np.array(vals), np.array(pr)
    m = float(np.sum(pr * vals))
    return float(np.sqrt(np.sum(pr * (vals - m) ** 2)))


def a6_planted_z():
    z = np.random.default_rng(686).standard_normal(A6["N"])
    z = z - np.median(z)
    return z


def a6_planted(scale=1.0):
    """planted (eps, sin) for base and phi: eps = scale * predicted * (1 + 0.05 z) with median(z) = 0, sin = predicted (deterministic)"""
    z = a6_planted_z()
    return {n: dict(eps=list(scale * A6["PRED_EPS"][n] * (1 + 0.05 * z)), sin=[A6["PRED_SIN"][n]] * A6["N"]) for n in ("base", "phi")}


def a6_tests_A(ens):
    """A6 rows: name -> (A, ratio to the prediction, ok)"""
    out = {}
    for n, e in ens.items():
        eps, sn = e["eps"], e["sin"]
        if FMUT == "drop_real":
            eps, sn = eps[:-1], sn[:-1]
        A = a6_A(eps, sn)
        r, ok = a6_within(A, A6["PRED_A"][n], A6["FACTOR_A"])
        out[n] = (A, r, ok)
    return out


def a6_pred_sin(n):
    return A6["PRED_SIN"][n] / (A6["G1"] / A6["G0"] if FMUT == "sin_nogamma" else 1.0)


def a6_pred_eps(n):
    return A6["PRED_EPS"][n] * (A6["G1"] / A6["G0"] if FMUT == "epsy_const" else 1.0)


def a6_stats_row(g):
    st = fl_stats(g)
    return st["mean"], st["std"], st["rms"]


def run_a6_check(args):
    global FMUT
    FMUT = args.mutate
    import mpmath as mp
    mp.mp.dps = 60
    d6, d271, drep = args.dir, args.dir271, args.repro
    only = set(args.only.split(",")) if args.only else None
    want = lambda n: only is None or n in only
    NAMES = ("base", "phi")
    # ---- controls on planted data and on #271's stored ensembles
    if want("C6_STATS"):
        bad, near = [], []
        for key, exp in A6["STATS"].items():
            e = a6_ens(d271, *key)
            got = a6_stats_row(e["gaps"])
            for what, v, x in zip(("mean", "std", "rms"), got, exp):
                unit = 10.0 ** (int(x.split("e")[1]) - 1)
                if abs(v - float(x)) > unit:
                    bad.append((key, what, f"{v:.3e}", x))
                elif abs(v - float(x)) > 0.5 * unit:
                    near.append(f"{key} {what} {v:.3e} against {x}")
        report("C6_STATS", not bad, f"the mean, std and rms of #271's four ensembles at (5, 6000) and (6, 12000), gaps against the cplanes D, reproduce the 12 printed values within one unit of the last digit"
               + (f"; differ: {bad}" if bad else "") + (f"; beyond half a unit: {'; '.join(near)}" if near else ""))
    if want("C6_EXPO"):
        res = {}
        for p in (2.0, 2.29, 1.71, 2.31, 1.69, 1.0, 3.0):
            r0 = 1e-10
            r1 = r0 * (A6["G1"] / A6["G0"]) ** p
            ph = a6_expo(r0, r1)
            res[p] = (ph, abs(ph - 2.0) <= A6["EXPO_BAR"])
        want_pass = {2.0: True, 2.29: True, 1.71: True, 2.31: False, 1.69: False, 1.0: False, 3.0: False}
        ok = all(res[p][1] == want_pass[p] for p in res) and all(abs(res[p][0] - p) < 1e-9 for p in res)
        report("C6_EXPO", ok, "planted rms ratios 12^p: " + ", ".join(f"p {p:g} read {res[p][0]:.4f} {'in' if res[p][1] else 'out'}" for p in res) + " (in: 2, 2.29, 1.71; out: 2.31, 1.69, 1, 3; recovery 1e-9)")
    if want("C6_EXPO_MC"):
        rng = np.random.default_rng(A6["SEED"])
        cov = {}
        for p in (2.0, 1.5, 2.5):
            hit = 0
            for _ in range(4000):
                g0 = rng.standard_normal(A6["N"]) * 1e-10
                g1 = rng.standard_normal(A6["N"]) * 1e-10 * (A6["G1"] / A6["G0"]) ** p
                hit += abs(a6_expo(a6_rms(g0), a6_rms(g1)) - 2.0) <= A6["EXPO_BAR"]
            cov[p] = hit / 4000.0
        ok = 0.90 <= cov[2.0] <= 0.99 and cov[1.5] <= 0.20 and cov[2.5] <= 0.20
        report("C6_EXPO_MC", ok, f"4000 simulated Gaussian ensemble pairs (n = {A6['N']}, seed {A6['SEED']}): share with |p_rms - 2| <= {A6['EXPO_BAR']}: {cov[2.0]:.3f} at true p = 2 (bar 0.90 .. 0.99), "
               f"{cov[1.5]:.3f} at 1.5 and {cov[2.5]:.3f} at 2.5 (bar <= 0.20)")
    if want("C6_A"):
        rows, okp = [], True
        for sc, want_ok in ((1.0, True), (1.9, True), (1 / 1.9, True), (2.1, False), (1 / 2.1, False), (4.0, False)):
            t = a6_tests_A(a6_planted(sc))
            got = all(v[2] for v in t.values())
            rows.append(f"{sc:.3f}:{'in' if got else 'out'}")
            okp = okp and (got == want_ok)
        same = a6_boot_A([1.0] * 8, [2.0] * 8)["sd"]
        x = [float(i) * 1e-14 for i in (1, 2, 4, 7, 11, 16, 22, 29)]
        b = a6_boot_A(x, [1.0] * 8, B=40000)["sd"]
        ex = a6_exact_sd_median(x)
        okb = same == 0.0 and abs(b / ex - 1.0) <= 0.10
        report("C6_A", okp and okb, f"planted A at scale x the prediction: {' '.join(rows)} (in: 1, 1.9, 1/1.9; out: 2.1, 1/2.1, 4); the bootstrap SD of identical members {same:g}, of a planted spread {b:.3e} against the exact "
               f"resampling SD of the median {ex:.3e} (ratio {b / ex:.3f}, bar 10%)")
    if want("C6_SCALE"):
        ok_p, ok_bad = True, True
        for n in NAMES:
            z = a6_planted_z()
            epsp = float(np.median(A6["PRED_EPS"][n] * (1 + 0.05 * z)))
            sinp = A6["PRED_SIN"][n]
            ok_p = ok_p and a6_within(epsp, a6_pred_eps(n), A6["FACTOR_EPS"])[1] and a6_within(sinp, a6_pred_sin(n), A6["FACTOR_SIN"])[1]
            ok_bad = ok_bad and (not a6_within(epsp / 6.0, a6_pred_eps(n), A6["FACTOR_EPS"])[1]) and (not a6_within(sinp * 6.0, a6_pred_sin(n), A6["FACTOR_SIN"])[1])
        report("C6_SCALE", ok_p and ok_bad, f"planted eps_Y at the predicted value and sine at the predicted value pass EPS6 and SIN6 (both names) ({ok_p}); eps_Y / 6 and sine x 6 are rejected ({ok_bad})")
    if want("C6_COMPLETE"):
        keys = [(6, 1000.0, n) for n in NAMES]
        cnt = {k: A6["N"] for k in keys}
        bad, dup = fl_complete(cnt, dict(cnt))
        report("C6_COMPLETE", not bad and not dup, f"a synthetic complete set ({len(keys)} ensembles of {A6['N']} distinct realizations) is complete" + (f"; short {bad}, repeated {dup}" if bad or dup else ""))
    if want("C6_PRED"):
        worst = 0.0
        rows = []
        for n in NAMES:
            e12 = a6_ens(d271, 6, 12000.0, n)
            e5 = a6_ens(d271, 5, 6000.0, n)
            src = e5 if FMUT == "pred_l5" else e12
            gr = (6.0 if FMUT == "pred_l5" else 12.0)
            A = a6_A(src["eps"], src["sin"]) / gr ** 2
            s = float(np.median(src["sin"])) * gr
            ep = float(np.median(src["eps"])) / gr
            for what, v, decl in (("A", A, A6["PRED_A"][n]), ("sin", s, A6["PRED_SIN"][n]), ("eps", ep, A6["PRED_EPS"][n])):
                worst = max(worst, abs(v / decl - 1.0))
                rows.append(f"{n} {what} {v:.3e} (declared {decl:.3e})")
        report("C6_PRED", worst <= A6["PRED_TOL"], f"the declared predictions A, smallest sine and eps_Y at (6, 1000) recomputed from #271's (6, 12000) ensembles / gamma scaling: worst {worst:.1%} (bar {A6['PRED_TOL']:.0%}); " + "; ".join(rows))
    if want("C6_DQUOTE"):
        worst, rows = 0.0, []
        for l, fn in ((6, os.path.join(d6, "cplanes_l6_g1000_base.json")), (5, os.path.join(d271, "cplanes_l5_g1000_base.json"))):
            if not os.path.exists(fn):
                continue
            D = abs(float(mp.mpf(json.load(open(fn))["d"])))
            q = A6["DQUOTE"][5 if (FMUT == "dquote_swap" and l == 6) else l]
            worst = max(worst, abs(D / q - 1.0))
            rows.append(f"l = {l}: {D:.4e} against the note's {q:.2e}")
        report("C6_DQUOTE", bool(rows) and worst <= A6["DQUOTE_TOL"], f"the crate's D at gamma = 1000, base, against the note's quoted 2.76e-10 (l = 6) and 1.93e-10 (l = 5): worst {worst:.2%} (bar {A6['DQUOTE_TOL']:.0%}); " + "; ".join(rows))
    if want("C6_BUILD") and drep:
        a = a6_load_cp(drep, 5, 1000.0, "base")
        b = json.load(open(fl_cp_path(d271, 6, 12000.0, "base"))) if FMUT == "build_l6" else a6_load_cp(d271, 5, 1000.0, "base")
        dd = float(abs(mp.mpf(a["d"]) / mp.mpf(b["d"]) - 1.0))
        f = lambda m: np.array([[float(x) for x in c] for c in m]).T
        ok = dd <= A6["BUILD_D"]
        pl = []
        if ok and np.shape(f(a["y"])) == np.shape(f(b["y"])) and np.shape(f(a["z"])) == np.shape(f(b["z"])):
            pl = [sin_max(f(a["y"]), f(b["y"])), sin_max(f(a["z"]), f(b["z"]))]
            ok = max(pl) <= A6["BUILD_PLANE"]
        elif ok:
            ok = False
        report("C6_BUILD", ok, f"the crate built here against #271's (5, 1000, base) planes file: D relative difference {dd:.1e} (bar {A6['BUILD_D']:.0e})" + (f"; plane angles {pl[0]:.1e}, {pl[1]:.1e} (bar {A6['BUILD_PLANE']:.0e})" if pl else ""))
    if want("C6_REPRO") and drep:
        fn = os.path.join(d271, "floor_l5_g1000_base_e1.jsonl" if FMUT == "repro_e1" else "floor_l5_g1000_base_e0.jsonl")
        ra = json.loads(open(os.path.join(drep, "floor_l5_g1000_base_e0.jsonl")).readline())
        rb = json.loads(open(fn).readline())
        dd = abs(ra["D"] / rb["D"] - 1.0)
        re_, oke = a6_within(ra["eps_y"], rb["eps_y"], A6["REPRO_EPS"])
        report("C6_REPRO", ra["status"] == "done" and dd <= A6["REPRO_D"] and oke, f"(5, 1000, base, e = 0) rerun here against #271's record: |D / D' - 1| = {dd:.1e} (bar {A6['REPRO_D']:.0e}; bit-identical {ra['D'] == rb['D']}), "
               f"eps_Y {ra['eps_y']:.3e} against {rb['eps_y']:.3e} (ratio {re_:.2f}, bar {A6['REPRO_EPS']:g})")
    if want("C6_REPRO8") and drep:
        mine, theirs = a6_ens(drep, 5, A6["G0"], "base"), a6_ens(d271, 5, A6["G0"], "base")
        if mine is None or len(mine["gaps"]) < A6["N"]:
            report("C6_REPRO8", None, f"fewer than {A6['N']} realizations of (5, 1000, base) in --repro ({0 if mine is None else len(mine['gaps'])})")
        else:
            gh = [x * (10.0 if FMUT == "repro_scale" else 1.0) for x in mine["gaps"]]
            s1, s2 = fl_stats(gh), fl_stats(theirs["gaps"])
            r_std, ok_std = a6_within(s1["std"], s2["std"], 3.0)
            zd = (s1["mean"] - s2["mean"]) / math.sqrt(s1["std"] ** 2 / s1["n"] + s2["std"] ** 2 / s2["n"])
            r_eps, ok_eps = a6_within(float(np.median(mine["eps"])), float(np.median(theirs["eps"])), 3.0)
            report("C6_REPRO8", ok_std and abs(zd) <= FL["NSTD"] and ok_eps, f"(5, 1000, base) here ({s1['n']} realizations) against #271's ({s2['n']}): std {fmt(s1['std'])} against {fmt(s2['std'])} (ratio {r_std:.2f}, bar 1/3 .. 3), "
                   f"means {fmt(s1['mean'])} against {fmt(s2['mean'])} (z {zd:+.2f}, bar 3), median eps_Y {fmt(np.median(mine['eps']))} against {fmt(np.median(theirs['eps']))} (ratio {r_eps:.2f}, bar 3); "
                   f"A_5 here {a6_A(mine['eps'], mine['sin']):.3e}, #271's {a6_A(theirs['eps'], theirs['sin']):.3e}")
    if want("C6_J6") and args.jtable6 and drep:
        import hashlib
        md = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
        rj = os.path.join(drep, "crate_jtable_l6_regen.jsonl")
        rs = os.path.join(drep, "crate_star_steps_regen.jsonl")
        ok_j, ok_s = md(rj) == md(args.jtable6), md(rs) == md(args.steps)
        report("C6_J6_FILES", ok_j and ok_s, f"jtable --l=6 regenerated here byte-identical to #271's ({ok_j}, md5 {md(rj)}), star steps byte-identical ({ok_s}, md5 {md(rs)})")
        check_CJ_l(args.steps, args.jtable6, 6, [A6["G0"]])
    # ---- real data
    ens = {}
    for n in NAMES:
        e = a6_ens(d6, 6, A6["G0"], n)
        if e is not None:
            ens[n] = e
    if not ens:
        print("no realizations at (6, 1000) in --dir")
    if want("COMPLETE6"):
        need = {(6, A6["G0"], n): A6["N"] for n in NAMES}
        cnt = {k: (len(ens[k[2]]["es"]) if k[2] in ens else 0) for k in need}
        dis = {k: (ens[k[2]]["n_distinct"] if k[2] in ens else 0) for k in need}
        bad, dup = fl_complete(cnt, dis)
        report("COMPLETE6", not bad and not dup, f"{sum(cnt.values())} of {sum(need.values())} realizations present and finished: " + ", ".join(f"({k[0]}, {k[1]:g}, {k[2]}) {c}" for k, c in cnt.items())
               + (f"; short {sorted(bad)}" if bad else "") + (f"; repeated D in {sorted(dup)}" if dup else ""))
    if not ens:
        _a6_summary()
        return
    allrecs = [r for e in ens.values() for r in e["recs"]]
    if want("IDD6"):
        w = fl_idd(allrecs)
        report("IDD6", w <= FL["IDD_BAR"], f"|D| equals the product of the three sines on all {len(allrecs)} realizations at (6, 1000): worst {w:.1e} (bar {FL['IDD_BAR']:.0e})")
    e12 = {n: a6_ens(d271, 6, A6["G1"], n) for n in NAMES}
    e5b = a6_ens(drep, 5, A6["G0"], "base") if drep else None
    e5p = a6_ens(d6, 5, A6["G0"], "phi")
    e5 = {"base": e5b, "phi": e5p}
    e5_271 = a6_ens(d271, 5, A6["G0"], "base")
    tA = a6_tests_A(ens)
    for n in NAMES:
        if n not in ens:
            continue
        e = ens[n]
        gs = e["gaps"]
        st = fl_stats(gs)
        bA = a6_boot_A(e["eps"], e["sin"])
        A = a6_A(e["eps"], e["sin"])
        print(f"  (6, 1000, {n}) n={st['n']} mean {fmt(st['mean'])} std {fmt(st['std'])} rms {fmt(st['rms'])} | median eps_Y {fmt(np.median(e['eps']))} smallest sine {fmt(np.median(e['sin']))} "
              f"A_6 = {A:.3e} (bootstrap SD {bA['sd']:.2e} = {bA['sd'] / A:.0%}, 16..84% {bA['lo']:.2e} .. {bA['hi']:.2e}; per-realization eps_Y/sin range {min(np.array(e['eps']) / np.array(e['sin'])):.2e} .. {max(np.array(e['eps']) / np.array(e['sin'])):.2e})")
        print("    signed gaps: " + " ".join(f"{x:+.3e}" for x in gs) + " | eps_Y: " + " ".join(f"{x:.2e}" for x in e["eps"]) + " | walls: " + " ".join(f"{r['wall']:.0f}" for r in e["recs"]))
    if want("A6"):
        bad = [n for n, v in tA.items() if not v[2]]
        report("A6", not bad, "A_6 within a factor 2 of the B1 prediction (1.84e-10 base, 2.71e-10 phi): " + "; ".join(f"{n} {v[0]:.3e} ratio {v[1]:.2f}" for n, v in tA.items()) + (f"; outside: {bad}" if bad else ""))
    if want("RATIO"):
        rows, bad, nov = [], [], []
        for n in NAMES:
            if n not in ens:
                continue
            if e5[n] is None:
                nov.append(n)
                continue
            A5 = a6_A(e5[n]["eps"], e5[n]["sin"])
            r = tA[n][0] / A5
            rr, ok = a6_within(r, A6["PRED_RATIO"][n], A6["FACTOR_A"])
            rows.append(f"{n} A_6 / A_5 = {r:.2f} (A_5 here {A5:.3e}, n={len(e5[n]['eps'])}; predicted {A6['PRED_RATIO'][n]:g}, ratio {rr:.2f}; B2 0.70)")
            if not ok:
                bad.append(n)
        report("RATIO", ((not bad) if rows else None), "A_6 / A_5 (A_5 of this machine, rtol 1e-10, gamma 1000, A3) within a factor 2 of the B1 prediction: " + "; ".join(rows) + (f"; no verdict without S5: {nov}" if nov else "") + (f"; outside: {bad}" if bad else ""))
    if want("SIN6"):
        rows, bad = [], []
        for n in ens:
            r, ok = a6_within(float(np.median(ens[n]["sin"])), a6_pred_sin(n), A6["FACTOR_SIN"])
            rows.append(f"{n} {np.median(ens[n]['sin']):.3e} ratio {r:.3f}")
            if not ok:
                bad.append(n)
        report("SIN6", not bad, "median smallest sine within a factor 1.2 of 6.88e-5, 3.42e-5: " + "; ".join(rows) + (f"; outside: {bad}" if bad else ""))
    if want("EPS6"):
        rows, bad = [], []
        for n in ens:
            r, ok = a6_within(float(np.median(ens[n]["eps"])), a6_pred_eps(n), A6["FACTOR_EPS"])
            rows.append(f"{n} {np.median(ens[n]['eps']):.3e} ratio {r:.2f}")
            if not ok:
                bad.append(n)
        report("EPS6", not bad, "median eps_Y within a factor 2 of 1.25e-14, 9.2e-15: " + "; ".join(rows) + (f"; outside: {bad}" if bad else ""))
    if want("EXPO"):
        rows, bad = [], []
        for n in ens:
            if e12[n] is None:
                continue
            g0, g1 = ens[n]["gaps"], e12[n]["gaps"]
            r0, r1 = a6_rms(g0), a6_rms(g1)
            p = a6_expo(r0, r1)
            b = a6_boot_p(g0, g1)
            rows.append(f"{n} rms {fmt(r0)} at 1000 (n={len(g0)}), {fmt(r1)} at 12000 (n={len(g1)}): p_rms = {p:.2f} (bootstrap SD {b['sd']:.2f}, 16..84% {b['lo']:.2f} .. {b['hi']:.2f}; (p - 2) / SD = {(p - 2.0) / b['sd']:+.2f})")
            if abs(p - 2.0) > A6["EXPO_BAR"]:
                bad.append(n)
        report("EXPO", (not bad) if rows else None, f"the exponent p_rms of the floor between 1000 and 12000, |p - 2| <= {A6['EXPO_BAR']}: " + "; ".join(rows) + (f"; outside: {bad}" if bad else ""))
    if want("EXPO_A"):
        rows, bad = [], []
        for n in ens:
            if e12[n] is None:
                continue
            p = a6_expo(a6_A(ens[n]["eps"], ens[n]["sin"]), a6_A(e12[n]["eps"], e12[n]["sin"]))
            b = a6_boot_pA(ens[n], e12[n])
            rows.append(f"{n} p_A = {p:.2f} (bootstrap SD {b['sd']:.2f}, 16..84% {b['lo']:.2f} .. {b['hi']:.2f})")
            if abs(p - 2.0) > A6["EXPO_BAR"]:
                bad.append(n)
        report("EXPO_A", (not bad) if rows else None, f"the mechanism's exponent p_A of eps_Y / sin(theta_min), |p - 2| <= {A6['EXPO_BAR']} (information; not part of the issue's pass): " + "; ".join(rows) + (f"; outside: {bad}" if bad else ""))
    # information, not checks
    for n in ens:
        A = tA[n][0]
        rms = fl_stats(ens[n]["gaps"])["rms"]
        pr = FL["A"][n]
        print(f"INFO {n}: A_6 / declared A (rtol 1e-13, l = 5) = {A / pr:.2f}; rms of the gaps / declared A = {rms / pr:.2f} (#271's PRED rule at gamma = 1000: 1/3 .. 3); rms / A_6 = {rms / A:.2f}; "
              f"rms of #271's (6, 12000) / 144 = {(a6_rms(e12[n]['gaps']) / 144.0 if e12[n] else float('nan')):.3e}")
        if n == "base" and e5_271 is not None:
            A5s = a6_A(e5_271["eps"], e5_271["sin"])
            print(f"INFO RATIO_271 base: A_6 / A_5 (#271's sprite2 ensemble, {A5s:.3e}) = {A / A5s:.2f} (predicted 0.62); machine-corrected A_6 = A_6 x (A_5 sprite2 / A_5 here) = "
                  f"{(A * A5s / a6_A(e5b['eps'], e5b['sin']) if e5b else float('nan')):.3e} against 1.84e-10")
        if e5[n] is not None:
            A5 = a6_A(e5[n]["eps"], e5[n]["sin"])
            print(f"INFO {n}: the carry A_6 = A_5 (matched, {A5:.3e}) against the measured {A:.3e}: ratio measured / carried {A / A5:.2f}; B1 predicts {A6['PRED_RATIO'][n]:g}, B2 0.70; within a factor 2 of the carry: {a6_within(A, A5, 2.0)[1]}")
    if getattr(args, "s5b", None) and drep and e5_271 is not None:
        from scipy import stats as sps
        h8, h16 = a6_ens(drep, 5, A6["G0"], "base"), a6_ens(args.s5b, 5, A6["G0"], "base")
        if h8 is not None and h16 is not None:
            eps, sn = h8["eps"] + h16["eps"], h8["sin"] + h16["sin"]
            bA = a6_boot_A(eps, sn)
            mw = sps.mannwhitneyu(eps, e5_271["eps"], alternative="two-sided")
            print(f"INFO S5b: (5, 1000, base) here on {len(eps)} realizations (e = 0 .. {len(eps) - 1}): median eps_Y {fmt(np.median(eps))}, A_5 = {a6_A(eps, sn):.3e} (bootstrap SD {bA['sd']:.2e} = {bA['sd'] / a6_A(eps, sn):.0%}, "
                  f"16..84% {bA['lo']:.2e} .. {bA['hi']:.2e}); sprite2's 8: median eps_Y {fmt(np.median(e5_271['eps']))}, A_5 = {a6_A(e5_271['eps'], e5_271['sin']):.3e}; "
                  f"Mann-Whitney two-sided p = {mw.pvalue:.3f} for the two eps_Y samples; gap std here {fmt(fl_stats(h8['gaps'] + h16['gaps'])['std'])} against sprite2's {fmt(fl_stats(e5_271['gaps'])['std'])}")
            if "base" in ens:
                A = a6_A(ens["base"]["eps"], ens["base"]["sin"])
                print(f"INFO S5b: A_6 (base) / A_5 here on {len(eps)} = {A / a6_A(eps, sn):.2f} (B1 predicts 0.62; the verdict RATIO of A3 uses the 8 of C6_REPRO8)")
    if getattr(args, "s12", None) and "base" in ens:
        from scipy import stats as sps
        h = a6_ens(args.s12, 6, A6["G1"], "base")
        if h is not None and e12["base"] is not None:
            g0, g1 = ens["base"]["gaps"], h["gaps"]
            p = a6_expo(a6_rms(g0), a6_rms(g1))
            b = a6_boot_p(g0, g1)
            pA = a6_expo(a6_A(ens["base"]["eps"], ens["base"]["sin"]), a6_A(h["eps"], h["sin"]))
            bA = a6_boot_pA(ens["base"], h)
            mw = sps.mannwhitneyu(h["eps"], e12["base"]["eps"], alternative="two-sided")
            print(f"INFO S12 (6, 12000, base) on this machine, n={len(g1)}: rms {fmt(a6_rms(g1))} (sprite2's {fmt(a6_rms(e12['base']['gaps']))}), median eps_Y {fmt(np.median(h['eps']))} (sprite2's {fmt(np.median(e12['base']['eps']))}), "
                  f"A_eff = {a6_A(h['eps'], h['sin']):.3e} (sprite2's {a6_A(e12['base']['eps'], e12['base']['sin']):.3e}), Mann-Whitney p = {mw.pvalue:.3f} for eps_Y; "
                  f"same-machine exponents with (6, 1000, base) here: p_rms = {p:.2f} (bootstrap SD {b['sd']:.2f}), p_A = {pA:.2f} (bootstrap SD {bA['sd']:.2f})")
    _a6_summary()


def _a6_summary():
    npass = sum(1 for _, ok in RESULTS if ok is True)
    nfail = [n for n, ok in RESULTS if ok is False]
    nskip = [n for n, ok in RESULTS if ok is None]
    print(f"SUMMARY: {npass} passed, {len(nfail)} failed{(' (' + ', '.join(nfail) + ')') if nfail else ''}, {len(nskip)} skipped of {len(RESULTS)}" + (f"  [mutation {FMUT}]" if FMUT else ""))
    sys.exit(1 if nfail else 0)


# ---------------------------------------------------------------------------------------------------------------
# #720: the floor A per BLAS.  Modes:
#     blas-info    the BLAS this process uses, as JSON (what `floor-run --record-blas` writes beside each realization)
#     blas-check   the planted controls, the checks on the realizations, and A per BLAS and kernel with the ratios against the predictions
# ---------------------------------------------------------------------------------------------------------------
BL = dict(
    N=24, BOOT=4000, SEED=720, MC=1000, MC_BOOT=1000, PIN=("Haswell", "Nehalem"),
    ENV=("OPENBLAS_CORETYPE", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"),
    KERNEL={"hsw": "Haswell", "nhm": "Nehalem", "acc": "accelerate"},
    A0=1.57e-10, MED_EPS=7.55e-15, EPS_MAC=5.7e-16, G_MAC=6.07e-12, SIN={5: 4.8138e-5, 6: 6.877e-5}, SIG={5: 0.89, 6: 0.54}, RMS_OVER_A=1.9,   # B_PRIOR recomputes them from raw
    R_PRED=0.075, R_FACTOR=6.0, CARRY=2.0, G_RATIO=0.02, LH=(0.62, 1.0), L_SD=2.0, PRIOR_TOL=0.03, PRIOR_TOL_SIG=0.05, SIN_TOL=1e-3,
    COV=(0.85, 0.97), T1_CARRY=0.50, T_WRONG=0.02, T13_MAC=0.90, L_TRUE_REJ=0.12, L_OTHER_REJ=0.30, H_P=1e-3, H_PASS=0.99, H_FAIL=0.95, KERNEL_FACTOR=2.0, POOL_P=0.01,
)


def bl_cpu():
    try:
        if sys.platform == "darwin":
            import subprocess
            return subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True, timeout=10).stdout.strip()
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except Exception:
        pass
    import platform
    return platform.processor() or platform.machine()


def bl_sym(lib, names, restype):
    for n in names:
        f = getattr(lib, n, None)
        if f is not None:
            f.restype = restype
            v = f()
            return v.decode() if isinstance(v, bytes) else v
    return None


def bl_libs():
    """the BLAS libraries this process has loaded; for OpenBLAS also the kernel it chose, its thread count and its configuration"""
    import ctypes
    import scipy.integrate
    import scipy.linalg
    np.linalg.qr(np.eye(3))
    if sys.platform == "darwin":
        c = ctypes.CDLL(None)
        c._dyld_get_image_name.restype = ctypes.c_char_p
        c._dyld_get_image_name.argtypes = [ctypes.c_uint32]
        c._dyld_image_count.restype = ctypes.c_uint32
        paths = [c._dyld_get_image_name(i).decode() for i in range(c._dyld_image_count())]
    else:
        paths = [p[5].strip() for p in (line.split(None, 5) for line in open("/proc/self/maps")) if len(p) == 6]
    out = []
    for p in sorted(set(paths)):
        low = p.lower()
        if not any(k in low for k in ("openblas", "accelerate", "libblas", "veclib", "mkl_rt")):
            continue
        d = dict(path=os.path.basename(p) if "openblas" in low else p)
        if "openblas" in low:
            lib = ctypes.CDLL(p)
            pre = [x + "openblas_get_" for x in ("scipy_", "")]
            d.update(corename=bl_sym(lib, [a + "corename" + b for a in pre for b in ("64_", "")], ctypes.c_char_p),
                     threads=bl_sym(lib, [a + "num_threads" + b for a in pre for b in ("64_", "")], ctypes.c_int),
                     config=bl_sym(lib, [a + "config" + b for a in pre for b in ("64_", "")], ctypes.c_char_p))
        out.append(d)
    return out


def bl_info():
    """what a sidecar holds: the machine, the BLAS and kernel in use (read from the libraries, not from the environment), versions and thread settings"""
    try:
        import platform
        import scipy
        libs = bl_libs()
        ob = [x for x in libs if "corename" in x]
        acc = any("accelerate" in x["path"].lower() for x in libs)
        names = sorted({x["corename"] for x in ob})
        return dict(machine=os.uname().nodename, cpu=bl_cpu(), system=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    env={k: os.environ.get(k) for k in BL["ENV"]}, libs=libs, blas="openblas" if ob else "accelerate" if acc else "unknown",
                    kernel=names[0] if len(names) == 1 else names if ob else "accelerate" if acc else "unknown")
    except Exception as ex:
        return dict(machine=os.uname().nodename, error=repr(ex))


def bl_ens(dirs, l, g=1000.0, name="base"):
    """the realizations (l, g, name) of the folders dirs as a6_ens gives them (gaps against the crate D of the cplanes file), with each one's sidecar (None if there is none); None if there are none"""
    import mpmath as mp
    mp.mp.dps = 60
    dirs = [dirs] if isinstance(dirs, str) else list(dirs)
    recs, side, cp, cpp = {}, {}, None, None
    for d in dirs:
        dat = fl_load(d).get((l, g, name), {})
        if dat and cp is None:
            cpp = fl_cp_path(d, l, g, name)
            cp = json.load(open(cpp))
        for e, r in dat.items():
            recs[e] = r
            fn = os.path.join(d, f"floor_l{l}_g{g:g}_{name}_e{e}.blas.json")
            side[e] = json.load(open(fn)) if os.path.exists(fn) else None
    if not recs:
        return None
    ref = mp.mpf(cp["d"])
    es = sorted(recs)
    for e in es:
        if recs[e]["crate_D"] != cp["d"]:
            raise RuntimeError(f"crate_D of the record e={e} differs from the cplanes file at ({l}, {g}, {name})")
    return dict(es=es, gaps=np.array([float(mp.mpf(recs[e]["D"]) / ref - 1) for e in es]), eps=np.array([recs[e]["eps_y"] for e in es]), sin=np.array([min(recs[e]["sines"]) for e in es]),
                recs=[recs[e] for e in es], side=[side[e] for e in es], n_distinct=len({repr(recs[e]["D"]) for e in es}), cp_d=cp["d"], cp_path=cpp)


def bl_lnA_boot(eps, sn, B, rng):
    """B draws of ln A_eff, each from one resample (with replacement, the same indices for both arrays); the values a6_boot(a6_A, ...) gives from the same stream.  boot8 resamples the first 8 only"""
    eps, sn = np.asarray(eps, dtype=float), np.asarray(sn, dtype=float)
    if FMUT == "boot8":
        eps, sn = eps[:8], sn[:8]
    i = rng.integers(0, len(eps), (B, len(eps)))
    return np.log(np.median(eps[i], axis=1) / np.median(sn[i], axis=1))


def bl_lnrms_boot(g, B, rng):
    g = np.asarray(g, dtype=float)
    if FMUT == "boot8":
        g = g[:8]
    i = rng.integers(0, len(g), (B, len(g)))
    return np.log(np.sqrt(np.mean(g[i] ** 2, axis=1)))


def bl_est(eps, sn, B, seed):
    """ln A_eff and the bootstrap SD of ln A_eff"""
    return math.log(a6_A(eps, sn)), float(bl_lnA_boot(eps, sn, B, np.random.default_rng(seed)).std(ddof=1))


def bl_est_rms(g, B, seed):
    return math.log(a6_rms(g)), float(bl_lnrms_boot(g, B, np.random.default_rng(seed)).std(ddof=1))


def bl_ratio(ea, eb, B, seed):
    """ln (A_a / A_b) and its bootstrap SD, each ensemble resampled on its own (ea, eb: dicts with eps and sin)"""
    rng = np.random.default_rng(seed)
    va, vb = bl_lnA_boot(ea["eps"], ea["sin"], B, rng), bl_lnA_boot(eb["eps"], eb["sin"], B, rng)
    return math.log(a6_A(ea["eps"], ea["sin"])) - math.log(a6_A(eb["eps"], eb["sin"])), float((va - vb).std(ddof=1))


def bl_verdict(R, s):
    """R = A_Accelerate / A_OpenBLAS, s = the bootstrap SD of ln R.  The windows: carry [1 / CARRY, CARRY], Mac [R_PRED / R_FACTOR, R_PRED R_FACTOR].  A window is reached if the interval R exp(+-2 s) meets it.
    carry: R in the carry window and the interval misses the Mac window; mac: the reverse; undecided: R in one window and the interval reaches the other; neither: R in neither window.  ratio_inv reads 1 / R"""
    if FMUT == "ratio_inv":
        R = 1.0 / R
    lo, hi = R * math.exp(-2.0 * s), R * math.exp(2.0 * s)
    c, m = (1.0 / BL["CARRY"], BL["CARRY"]), (BL["R_PRED"] / BL["R_FACTOR"], BL["R_PRED"] * BL["R_FACTOR"])
    in_c, in_m = c[0] <= R <= c[1], m[0] <= R <= m[1]
    reach_c, reach_m = hi >= c[0] and lo <= c[1], hi >= m[0] and lo <= m[1]
    if in_c:
        return "undecided" if reach_m else "carry"
    if in_m:
        return "undecided" if reach_c else "mac"
    return "neither"


def bl_lverdict(lnr, s):
    """r = A_6 / A_5: which of H(0.62) and H(1) the data reject (|ln r - ln h| > 2 s); l_swap reads A_5 / A_6"""
    if FMUT == "l_swap":
        lnr = -lnr
    rej = {h: abs(lnr - math.log(h)) > BL["L_SD"] * s for h in BL["LH"]}
    n = sum(rej.values())
    return rej, ("neither" if n == 2 else "undecided" if n == 0 else f"H({[h for h in BL['LH'] if not rej[h]][0]:g})")


def bl_plant(rng, A, l, n=None):
    """one planted ensemble of known A: eps_Y lognormal with median A sin and the SD of ln eps_Y seen on sprite1, the real smallest sine, Gaussian gaps of rms RMS_OVER_A x A"""
    n = n or BL["N"]
    s = BL["SIN"][l]
    return dict(eps=A * s * np.exp(BL["SIG"][l] * rng.standard_normal(n)), sin=np.full(n, s), gaps=BL["RMS_OVER_A"] * A * rng.standard_normal(n))


def bl_mixed(eps, gaps):
    """mix_blas: the second half of the ensemble comes from another BLAS (planted at the Mac's single-draw ratios R_PRED and G_RATIO)"""
    eps, gaps = np.array(eps, dtype=float), np.array(gaps, dtype=float)
    if FMUT == "mix_blas":
        h = len(eps) // 2
        eps[h:] *= BL["R_PRED"]
        gaps[h:] *= BL["G_RATIO"]
    return eps, gaps


def bl_homog(eps, gaps):
    """the smallest Mann-Whitney p of the first against the second half (ln eps_Y; |gap|)"""
    from scipy import stats
    eps, gaps = bl_mixed(eps, gaps)
    h = len(eps) // 2
    return min(stats.mannwhitneyu(np.log(eps[:h]), np.log(eps[h:]), alternative="two-sided").pvalue, stats.mannwhitneyu(np.abs(gaps[:h]), np.abs(gaps[h:]), alternative="two-sided").pvalue)


def bl_tag(sides, want_kernel, want_coretype):
    """each realization has a sidecar without an error; one BLAS, kernel, CPU, machine and version set across the ensemble; the kernel is the wanted one in every OpenBLAS library of the process
    (numpy's and scipy's), one thread each, OPENBLAS_CORETYPE as wanted.  mix_blas turns the second half's sidecars into Accelerate's; kernel_swap wants the other kernel"""
    if FMUT == "kernel_swap":
        want_kernel = {"Haswell": "Nehalem", "Nehalem": "Haswell"}.get(want_kernel, "Haswell")
    sides = list(sides)
    if FMUT == "mix_blas":
        sides[len(sides) // 2:] = [dict(machine="planted-mac", cpu="Apple M", blas="accelerate", kernel="accelerate", env={}, libs=[dict(path="Accelerate")])] * (len(sides) - len(sides) // 2)
    bad = []
    if any(s is None for s in sides):
        bad.append(f"{sum(s is None for s in sides)} without a sidecar")
    sides = [s for s in sides if s is not None]
    if any("error" in s for s in sides):
        bad.append("an error in a sidecar")
    sides = [s for s in sides if "error" not in s]
    for k in ("blas", "kernel", "cpu", "machine", "numpy", "scipy", "python"):
        v = {json.dumps(s.get(k)) for s in sides}
        if len(v) > 1:
            bad.append(f"{k} differs within the ensemble: {sorted(v)}")
    if sides:
        s0 = sides[0]
        if s0.get("kernel") != want_kernel:
            bad.append(f"kernel {s0.get('kernel')} (wanted {want_kernel})")
        if want_kernel == "accelerate":
            if s0.get("blas") != "accelerate" or s0["env"].get("VECLIB_MAXIMUM_THREADS") != "1":
                bad.append("not Accelerate on one thread")
        else:
            if s0.get("blas") != "openblas" or s0["env"].get("OPENBLAS_CORETYPE") != want_coretype:
                bad.append(f"blas {s0.get('blas')}, OPENBLAS_CORETYPE {s0['env'].get('OPENBLAS_CORETYPE')} (wanted {want_coretype})")
            ob = [x for x in s0.get("libs", []) if "corename" in x]
            if len(ob) < 2 or any(x["corename"] != want_kernel or x["threads"] != 1 for x in ob):
                bad.append(f"OpenBLAS libraries {[(x['path'], x['corename'], x['threads']) for x in ob]}")
    return not bad, "; ".join(bad)


def bl_basis(d686):
    """the numbers the predictions rest on, from #686's raw: sprite1's 24 (5, 1000, base) (e = 0 .. 7 repro, 8 .. 23 s5b), its 8 at (6, 1000), the Mac's one realization"""
    import mpmath as mp
    mp.mp.dps = 60
    e5 = bl_ens([os.path.join(d686, "repro"), os.path.join(d686, "s5b")], 5)
    e6 = bl_ens(os.path.join(d686, "jsonl"), 6)
    mac = json.loads(open(os.path.join(d686, "mac_review", "repro_mac", "floor_l5_g1000_base_e0.jsonl")).readline())
    use = e6 if FMUT == "prior_l6" else e5
    med = float(np.median(use["eps"]))
    return dict(e5=e5, e6=e6, med=med, A=a6_A(use["eps"], use["sin"]), eps_mac=mac["eps_y"], R=mac["eps_y"] / med, g_mac=float(mp.mpf(mac["D"]) / mp.mpf(mac["crate_D"]) - 1),
                sig5=float(np.std(np.log(e5["eps"]), ddof=1)), sig6=float(np.std(np.log(e6["eps"]), ddof=1)), sin5=float(np.median(e5["sin"])), sin6=float(np.median(e6["sin"])),
                bootA=a6_boot_A(use["eps"], use["sin"]))


def bl_print_row(label, e):
    g = e["gaps"]
    lnA, s = bl_est(e["eps"], e["sin"], BL["BOOT"], BL["SEED"])
    v = bl_lnA_boot(e["eps"], e["sin"], BL["BOOT"], np.random.default_rng(BL["SEED"]))
    lr, sr = bl_est_rms(g, BL["BOOT"], BL["SEED"])
    print(f"RESULT {label}: n {len(g)}  median eps_Y {fmt(np.median(e['eps']))}  SD ln eps_Y {np.std(np.log(e['eps']), ddof=1):.2f}  smallest sine {np.median(e['sin']):.4e}  "
          f"A_eff {math.exp(lnA):.3e} (bootstrap SD of ln {s:.3f}; 16-84% {math.exp(np.percentile(v, 16)):.3e} .. {math.exp(np.percentile(v, 84)):.3e})  "
          f"gaps: mean {fmt(np.mean(g))} std {fmt(np.std(g, ddof=1))} rms {fmt(a6_rms(g))} (bootstrap SD of ln {sr:.3f})", flush=True)


def run_blas_info(args):
    print(json.dumps(bl_info(), indent=1))


def run_blas_check(args):
    global FMUT
    FMUT = args.mutate
    import hashlib
    import subprocess
    import mpmath as mp
    mp.mp.dps = 60
    from scipy import stats
    only = set(args.only.split(",")) if args.only else None
    want = lambda n: only is None or n in only
    raw = args.raw
    d686, d271 = os.path.join(raw, "I686-negative-mass-sprite1"), os.path.join(raw, "I271-negative-mass-sprite2")
    lo, hi = BL["COV"]
    # ---- planted controls: ensembles of known A through the estimator and its bootstrap
    if want("B_PLANT_EQ"):
        p = bl_plant(np.random.default_rng(BL["SEED"]), BL["A0"], 5)
        a = a6_boot(a6_A, [p["eps"], p["sin"]], np.random.default_rng(BL["SEED"]), 4000)
        b = bl_lnA_boot(p["eps"], p["sin"], 4000, np.random.default_rng(BL["SEED"]))
        report("B_PLANT_EQ", len(a) == len(b) and bool(np.array_equal(np.log(a), b)), "the vectorized bootstrap draws of ln A_eff equal ln of a6_boot(a6_A, ...) from the same stream, 4000 draws of a planted ensemble (bit for bit)")
    if want("B_PLANT_A"):
        rng = np.random.default_rng(BL["SEED"])
        cov = {}
        for tag, A in (("A", BL["A0"]), ("70A", 70.0 * BL["A0"])):
            hit, hitg, rec = 0, 0, []
            for _ in range(BL["MC"]):
                p = bl_plant(rng, A, 5)
                la, s = bl_est(p["eps"], p["sin"], BL["MC_BOOT"], int(rng.integers(1 << 30)))
                lg, sg = bl_est_rms(p["gaps"], BL["MC_BOOT"], int(rng.integers(1 << 30)))
                hit += abs(la - math.log(A)) <= 2.0 * s
                hitg += abs(lg - math.log(BL["RMS_OVER_A"] * A)) <= 2.0 * sg
                rec.append(la)
            cov[tag] = (hit / BL["MC"], hitg / BL["MC"], math.exp(float(np.median(rec))) / A)
        ok = all(lo <= c[0] <= hi and lo <= c[1] <= hi for c in cov.values())
        report("B_PLANT_A", ok, f"{BL['MC']} planted ensembles of n = {BL['N']} at A = {BL['A0']:.2e} and 70 A (bootstrap {BL['MC_BOOT']}): share with |ln A_hat - ln A| <= 2 s: "
               + "; ".join(f"{k}: A_eff {c[0]:.3f}, rms gap {c[1]:.3f} (median estimate / truth {c[2]:.3f})" for k, c in cov.items()) + f" (bar {lo} .. {hi})")
    if want("B_PLANT_R"):
        rng = np.random.default_rng(BL["SEED"] + 1)
        tally = {}
        for tag, Rt in (("1", 1.0), ("1/13.3", 1.0 / 13.3), ("1/70", 1.0 / 70.0)):
            cnt = dict(carry=0, mac=0, undecided=0, neither=0)
            for _ in range(BL["MC"]):
                pa, pb = bl_plant(rng, BL["A0"] * Rt, 5), bl_plant(rng, BL["A0"], 5)
                lnR, s = bl_ratio(pa, pb, BL["MC_BOOT"], int(rng.integers(1 << 30)))
                cnt[bl_verdict(math.exp(lnR), s)] += 1
            tally[tag] = {k: v / BL["MC"] for k, v in cnt.items()}
        t1, t13, t70 = tally["1"], tally["1/13.3"], tally["1/70"]
        ok = t1["carry"] >= BL["T1_CARRY"] and t1["mac"] <= BL["T_WRONG"] and t13["mac"] >= BL["T13_MAC"] and t13["carry"] <= BL["T_WRONG"] and t70["carry"] <= BL["T_WRONG"]
        report("B_PLANT_R", ok, f"planted ensemble pairs (n = {BL['N']} each, {BL['MC']} per row), A_Accelerate / A_OpenBLAS true: " + "; ".join(f"{k}: " + ", ".join(f"{a} {b:.3f}" for a, b in v.items()) for k, v in tally.items())
               + f" (bar: true 1: carry >= {BL['T1_CARRY']}, mac <= {BL['T_WRONG']}; true 1/13.3: mac >= {BL['T13_MAC']}, carry <= {BL['T_WRONG']}; true 1/70: carry <= {BL['T_WRONG']})")
    if want("B_PLANT_L"):
        rng = np.random.default_rng(BL["SEED"] + 2)
        rows, ok = [], True
        for rt in BL["LH"]:
            rej_true = rej_other = 0
            for _ in range(BL["MC"]):
                p5, p6 = bl_plant(rng, BL["A0"], 5), bl_plant(rng, BL["A0"] * rt, 6)
                rng2 = np.random.default_rng(int(rng.integers(1 << 30)))
                v5, v6 = bl_lnA_boot(p5["eps"], p5["sin"], BL["MC_BOOT"], rng2), bl_lnA_boot(p6["eps"], p6["sin"], BL["MC_BOOT"], rng2)
                lnr = math.log(a6_A(p6["eps"], p6["sin"])) - math.log(a6_A(p5["eps"], p5["sin"]))
                rej, _ = bl_lverdict(lnr, float((v6 - v5).std(ddof=1)))
                rej_true += rej[rt]
                rej_other += rej[[h for h in BL["LH"] if h != rt][0]]
            rows.append(f"true {rt:g}: the true H rejected {rej_true / BL['MC']:.3f}, the other rejected {rej_other / BL['MC']:.3f}")
            ok = ok and rej_true / BL["MC"] <= BL["L_TRUE_REJ"] and rej_other / BL["MC"] >= BL["L_OTHER_REJ"]
        report("B_PLANT_L", ok, f"planted (5, 6) pairs of n = {BL['N']}: " + "; ".join(rows) + f" (bar: true H rejected <= {BL['L_TRUE_REJ']}, other rejected >= {BL['L_OTHER_REJ']})")
    if want("B_PLANT_H"):
        rng = np.random.default_rng(BL["SEED"] + 3)
        npass = nmix = 0
        for _ in range(BL["MC"]):
            p = bl_plant(rng, BL["A0"], 5)
            npass += bl_homog(p["eps"], p["gaps"]) >= BL["H_P"]
            FM, FMUT = FMUT, "mix_blas"
            nmix += bl_homog(p["eps"], p["gaps"]) < BL["H_P"]
            FMUT = FM
        report("B_PLANT_H", npass / BL["MC"] >= BL["H_PASS"] and nmix / BL["MC"] >= BL["H_FAIL"], f"split-half Mann-Whitney (ln eps_Y, |gap|, p >= {BL['H_P']:g}) on {BL['MC']} planted ensembles of n = {BL['N']}: homogeneous pass {npass / BL['MC']:.3f} (bar {BL['H_PASS']}); "
               f"second half from another BLAS (eps_Y x {BL['R_PRED']}, gap x {BL['G_RATIO']}) flagged {nmix / BL['MC']:.3f} (bar {BL['H_FAIL']})")
    if want("B_PLANT_T"):
        s0 = bl_info()
        ok0, why0 = bl_tag([s0] * BL["N"], s0["kernel"], s0["env"].get("OPENBLAS_CORETYPE"))
        report("B_PLANT_T", ok0, f"{BL['N']} copies of this process's sidecar ({s0.get('blas')}, kernel {s0.get('kernel')}) pass the tag check" + (f"; {why0}" if why0 else ""))
    if want("B_PIN") and args.pin:
        ok, rows = True, []
        for k in BL["PIN"]:
            env = dict(os.environ, OPENBLAS_CORETYPE=k, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
            si = json.loads(subprocess.run([sys.executable, os.path.abspath(__file__), "blas-info"], env=env, capture_output=True, text=True, check=True).stdout)
            got, why = bl_tag([si], k, k)
            ok = ok and got
            rows.append(f"{k}: {[(x['path'], x['corename']) for x in si['libs'] if 'corename' in x]}" + (f" ({why})" if why else ""))
        env = {k: v for k, v in os.environ.items() if k != "OPENBLAS_CORETYPE"}
        sd = json.loads(subprocess.run([sys.executable, os.path.abspath(__file__), "blas-info"], env=env, capture_output=True, text=True, check=True).stdout)
        report("B_PIN", ok, "a fresh process with OPENBLAS_CORETYPE set runs the kernel it names in both OpenBLAS libraries (numpy's and scipy's), one thread: " + "; ".join(rows) + f"; unset: kernel {sd.get('kernel')} on {sd.get('cpu')}")
    # ---- the basis of the predictions, recomputed from #686's raw
    if want("B_PRIOR") and os.path.isdir(d686):
        b = bl_basis(d686)
        rows = [("median eps_Y of sprite1's 24", b["med"], BL["MED_EPS"], BL["PRIOR_TOL"]), ("A_eff of sprite1's 24", b["A"], BL["A0"], BL["PRIOR_TOL"]), ("the Mac's eps_Y", b["eps_mac"], BL["EPS_MAC"], BL["PRIOR_TOL"]),
                ("the Mac's signed gap", b["g_mac"], BL["G_MAC"], 0.01), ("the Mac's eps_Y / sprite1's median", b["R"], BL["R_PRED"], BL["PRIOR_TOL"]),
                ("SD of ln eps_Y (5)", b["sig5"], BL["SIG"][5], BL["PRIOR_TOL_SIG"]), ("SD of ln eps_Y (6, n = 8)", b["sig6"], BL["SIG"][6], BL["PRIOR_TOL_SIG"]),
                ("smallest sine (5)", b["sin5"], BL["SIN"][5], BL["SIN_TOL"]), ("smallest sine (6)", b["sin6"], BL["SIN"][6], BL["SIN_TOL"])]
        bad = [f"{n} {v:.4g} against {d:.4g}" for n, v, d, t in rows if abs(v / d - 1.0) > t]
        report("B_PRIOR", not bad, "the declared basis of the predictions recomputed from I686's raw: " + "; ".join(f"{n} {v:.4g} (declared {d:.4g}, bar {t:.1%})" for n, v, d, t in rows) + f"; bootstrap SD of A_eff {b['bootA']['sd']:.2e} (seed {A6['SEED']})"
               + (f"; OUT: {'; '.join(bad)}" if bad else ""))
    # ---- the realizations
    ens = {}
    for base, tags in ((args.dir, ("hsw", "nhm")), (args.mac, ("acc",))):
        for k in tags:
            for l in (5, 6):
                if base and os.path.isdir(os.path.join(base, f"{k}_l{l}")):
                    e = bl_ens(os.path.join(base, f"{k}_l{l}"), l)
                    if e:
                        ens[(k, l)] = e
    stand_in = not ens and os.path.isdir(d686)
    chk = ens if ens else ({("s686", 5): bl_ens([os.path.join(d686, "repro"), os.path.join(d686, "s5b")], 5)} if stand_in else {})
    if chk:
        print(f"INFO realizations read: {', '.join(f'{k[0]} l={k[1]} n={len(v['es'])}' for k, v in chk.items())}" + ("  (no --dir: #686's sprite1 ensemble stands in)" if stand_in else ""), flush=True)
    if want("B_COMPLETE") and chk:
        bad = []
        for k, e in chk.items():
            es = e["es"][:-1] if FMUT == "drop_real" else e["es"]
            nd = e["n_distinct"] - (1 if FMUT == "drop_real" else 0)
            if es != list(range(BL["N"])) or nd != BL["N"]:
                bad.append(f"{k}: e {es[:1]}..{es[-1:]}, n {len(es)}, distinct D {nd}")
        report("B_COMPLETE", not bad, f"each of the {len(chk)} ensembles has the {BL['N']} realizations e = 0 .. {BL['N'] - 1}, pairwise different in D" + (f"; short or repeated: {'; '.join(bad)}" if bad else ""))
    if want("B_IDD") and chk:
        w = fl_idd([r for e in chk.values() for r in e["recs"]])
        report("B_IDD", w <= FL["IDD_BAR"], f"|D| equals the product of the three sines on all {sum(len(e['es']) for e in chk.values())} realizations: worst {w:.1e} (bar {FL['IDD_BAR']:.0e})")
    if want("B_HOMOG") and chk:
        rows, ok = [], True
        for k, e in chk.items():
            p = bl_homog(e["eps"], e["gaps"])
            ok = ok and p >= BL["H_P"]
            ee, gg = bl_mixed(e["eps"], e["gaps"])
            rows.append(f"{k[0]} l={k[1]}: p {p:.2g}" + (f" (A_eff of the mix {a6_A(ee, e['sin']):.2e} against {a6_A(e['eps'], e['sin']):.2e})" if FMUT == "mix_blas" else ""))
        report("B_HOMOG", ok, f"split-half Mann-Whitney (e < {BL['N'] // 2} against the rest; ln eps_Y and |gap|, smaller p, bar {BL['H_P']:g}): " + "; ".join(rows))
    if want("B_TAG") and ens:
        bad, rows = [], []
        for (k, l), e in ens.items():
            ok, why = bl_tag(e["side"], BL["KERNEL"][k], None if k == "acc" else BL["KERNEL"][k])
            rows.append(f"{k} l={l}: {'ok' if ok else why}")
            if not ok:
                bad.append(k)
        report("B_TAG", not bad, "each realization's sidecar names its BLAS, kernel (both OpenBLAS libraries read, one thread, OPENBLAS_CORETYPE as pinned) and machine, one set per ensemble: " + "; ".join(rows))
    if want("B_CRATE") and ens:
        sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
        ref = {}
        for (k, l), e in ens.items():
            if k != "acc":
                ref.setdefault(l, e)
        bad, rows = [], []
        for (k, l), e in sorted(ens.items(), key=lambda kv: (kv[0][1], kv[0][0])):
            r = ref.get(6 if (FMUT == "crate_l" and l == 5) else l)
            if r is None:
                continue
            dd = float(abs(mp.mpf(e["cp_d"]) / mp.mpf(r["cp_d"]) - 1))
            same = k == "acc" or sha(e["cp_path"]) == sha(r["cp_path"])
            rows.append(f"l={l} {k}: |dD/D| {dd:.1e}" + ("" if k == "acc" else (", file identical" if same else ", file differs")))
            if dd > A6["BUILD_D"] or not same:
                bad.append((k, l))
        report("B_CRATE", not bad and bool(rows), f"the crate's D is the same in every folder of an l (bar {A6['BUILD_D']:.0e}; the cplanes files byte-identical across the dh170 folders): " + "; ".join(rows))
    if want("B_REPRO") and args.dir and os.path.isdir(os.path.join(args.dir, "repro")):
        mine = bl_ens(os.path.join(args.dir, "repro"), 5)
        old = bl_ens([os.path.join(d686, "repro"), os.path.join(d686, "s5b")], 5)
        ie = 1 if FMUT == "repro_e1" else 0
        a, bb = mine["recs"][0], old["recs"][ie]
        ok = a["D"] == bb["D"] and a["eps_y"] == bb["eps_y"] and list(a["sines"]) == list(bb["sines"])
        tags_ok, why = bl_tag(mine["side"], "Haswell", None)
        pin = ens.get(("hsw", 5))
        same_pin = pin is not None and pin["recs"][0]["D"] == a["D"] and pin["recs"][0]["eps_y"] == a["eps_y"]
        n_id = sum(1 for e in range(BL["N"]) if pin is not None and pin["recs"][e]["D"] == old["recs"][e]["D"]) if pin is not None and len(pin["es"]) == len(old["es"]) else None
        report("B_REPRO", ok and tags_ok and same_pin, f"#686's stored (5, 1000, base, e = {ie}) on sprite1 against this machine's default kernel (sidecar: {mine['side'][0].get('kernel') if mine['side'][0] else None} on {mine['side'][0].get('cpu') if mine['side'][0] else None}): "
               f"D {a['D']!r} against {bb['D']!r}, eps_Y {a['eps_y']:.6e} against {bb['eps_y']:.6e}, sines {'equal' if list(a['sines']) == list(bb['sines']) else 'differ'}; tags {'ok' if tags_ok else why}; "
               f"equal to the Haswell-pinned e = 0: {same_pin}; information: of the 24 Haswell-pinned realizations {n_id} have D bit-identical to sprite1's")
    # ---- the estimates and the predictions
    if ens:
        for (k, l), e in sorted(ens.items(), key=lambda kv: (kv[0][1], kv[0][0])):
            bl_print_row(f"{k} l={l}", e)
        for l in (5, 6):
            for k in ("hsw", "nhm"):
                if ("acc", l) in ens and (k, l) in ens:
                    lnR, s = bl_ratio(ens[("acc", l)], ens[(k, l)], BL["BOOT"], BL["SEED"])
                    v = bl_verdict(math.exp(lnR), s)
                    lg = math.log(a6_rms(ens[("acc", l)]["gaps"]) / a6_rms(ens[(k, l)]["gaps"]))
                    print(f"PRED P_RATIO l={l}, A_Accelerate / A_{k}: R = {math.exp(lnR):.4f} (bootstrap SD of ln R {s:.3f}; 2 s interval {math.exp(lnR - 2 * s):.4f} .. {math.exp(lnR + 2 * s):.4f}) -> {v}"
                          f" [predicted {BL['R_PRED']} in {BL['R_PRED'] / BL['R_FACTOR']:.4f} .. {BL['R_PRED'] * BL['R_FACTOR']:.3f}; carry {1 / BL['CARRY']} .. {BL['CARRY']}]; information: rms gap ratio {math.exp(lg):.4f}", flush=True)
            if ("hsw", l) in ens and ("nhm", l) in ens:
                lnK, s = bl_ratio(ens[("nhm", l)], ens[("hsw", l)], BL["BOOT"], BL["SEED"])
                K = math.exp(lnK)
                pm = stats.mannwhitneyu(ens[("nhm", l)]["eps"], ens[("hsw", l)]["eps"], alternative="two-sided").pvalue
                print(f"PRED P_KERNEL l={l}, A_Nehalem / A_Haswell: {K:.3f} (bootstrap SD of ln {s:.3f}) -> {'held' if 1 / BL['KERNEL_FACTOR'] <= K <= BL['KERNEL_FACTOR'] else 'not held'} [predicted within {1 / BL['KERNEL_FACTOR']} .. {BL['KERNEL_FACTOR']}]; Mann-Whitney p of eps_Y {pm:.3f}", flush=True)
        for l in (5, 6):
            if ("hsw", l) in ens and ("nhm", l) in ens:
                h, n = ens[("hsw", l)], ens[("nhm", l)]
                print(f"INFO kernels l={l}: of the {min(len(h['es']), len(n['es']))} realizations {sum(x['D'] == y['D'] for x, y in zip(h['recs'], n['recs']))} have the same D under Haswell and Nehalem; e = 0: Haswell {h['recs'][0]['D']}, Nehalem {n['recs'][0]['D']}", flush=True)
        if ("acc", 5) in ens:
            a = ens[("acc", 5)]
            e0, le = a["recs"][0], np.log(a["eps"])
            old = json.loads(open(os.path.join(d686, "mac_review", "repro_mac", "floor_l5_g1000_base_e0.jsonl")).readline())
            same = e0["D"] == old["D"] and e0["eps_y"] == old["eps_y"] and list(e0["sines"]) == list(old["sines"])
            print(f"INFO Accelerate (5, 1000, base, e = 0) of this issue against #686's Mac review record: {'bit-identical' if same else 'differs'} (D, eps_Y, sines); its eps_Y {e0['eps_y']:.3e} is number {1 + int(np.sum(a['eps'] < e0['eps_y']))} of {len(a['eps'])} from the smallest "
                  f"(z of ln eps_Y {(math.log(e0['eps_y']) - le.mean()) / le.std(ddof=1):+.2f}, median {np.median(a['eps']):.3e}) and its |g| {abs(a['gaps'][0]):.2e} is number {1 + int(np.sum(np.abs(a['gaps']) < abs(a['gaps'][0])))} from the smallest", flush=True)
        groups = {k: (ens[(k, 5)], ens[(k, 6)]) for k in ("hsw", "nhm", "acc") if (k, 5) in ens and (k, 6) in ens}
        pool = {}
        if all(("hsw", l) in ens and ("nhm", l) in ens for l in (5, 6)):
            okp = all(1 / BL["KERNEL_FACTOR"] <= math.exp(bl_ratio(ens[("nhm", l)], ens[("hsw", l)], BL["BOOT"], BL["SEED"])[0]) <= BL["KERNEL_FACTOR"]
                      and stats.mannwhitneyu(ens[("nhm", l)]["eps"], ens[("hsw", l)]["eps"], alternative="two-sided").pvalue >= BL["POOL_P"] for l in (5, 6))
            if okp:
                groups["openblas"] = tuple(dict(eps=np.concatenate([ens[("hsw", l)]["eps"], ens[("nhm", l)]["eps"]]), sin=np.concatenate([ens[("hsw", l)]["sin"], ens[("nhm", l)]["sin"]])) for l in (5, 6))
            print(f"INFO the two OpenBLAS kernels are {'pooled' if okp else 'not pooled'} for A_6 / A_5 (pooled iff A_Nehalem / A_Haswell within {1 / BL['KERNEL_FACTOR']} .. {BL['KERNEL_FACTOR']} and Mann-Whitney p >= {BL['POOL_P']} at both l)", flush=True)
        for k, (e5, e6) in groups.items():
            lnr, s = bl_ratio(e6, e5, BL["BOOT"], BL["SEED"])
            rej, v = bl_lverdict(lnr, s)
            print(f"PRED P_L {k}: A_6 / A_5 = {math.exp(lnr):.3f} (bootstrap SD of ln {s:.3f}; 2 s interval {math.exp(lnr - 2 * s):.3f} .. {math.exp(lnr + 2 * s):.3f}); H(0.62) {'rejected' if rej[0.62] else 'not rejected'}, H(1) {'rejected' if rej[1.0] else 'not rejected'} -> {v}", flush=True)
    _a6_summary()


def case_key(o):
    return (o["l"], o["gamma"], o["variant"], o["rtol"], o["plant"], o.get("atol", 1e-14), o.get("extra_chunks", 0), o.get("rm_from"),
            o.get("noise_ulp", 0.0), o.get("noise_seed", 0), o.get("noise_row", 0.0))


def floats(s):
    return [float(x) for x in s.split(",")]


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("scipy")
    s.add_argument("--out", required=True)
    s.add_argument("--steps", required=True, help="crate star steps (star-steps)")
    s.add_argument("--l", type=int, default=5)
    s.add_argument("--gammas", type=floats, default=[1000.0])
    s.add_argument("--variants", type=lambda x: x.split(","), default=["base"])
    s.add_argument("--rtols", type=floats, default=[1e-10])
    s.add_argument("--plants", type=lambda x: x.split(","), default=["sci"])
    s.add_argument("--atol", type=float, default=1e-14)
    s.add_argument("--extra-chunks", dest="extra_chunks", type=lambda x: [int(y) for y in x.split(",")], default=[0], help="a list: one case per value")
    s.add_argument("--rm-from", dest="rm_from", default=None)
    s.add_argument("--jtable", default=None, help="crate J tables (j-table), for the plant crate_j")
    s.add_argument("--noise-ulp", dest="noise_ulp", type=float, default=0.0)
    s.add_argument("--noise-row", dest="noise_row", type=float, default=0.0)
    s.add_argument("--noise-seeds", dest="noise_seeds", type=lambda x: [int(y) for y in x.split(",")], default=[0])
    s.add_argument("--max-seconds", dest="max_seconds", type=float, default=7200)
    c = sub.add_parser("crate")
    c.add_argument("--out-dir", dest="out_dir", required=True)
    c.add_argument("--l", type=int, default=5)
    c.add_argument("--gammas", type=floats, default=[1000.0, 2000.0, 3000.0])
    c.add_argument("--qd", action="store_true", help="also the quad-double lane, at --qd-gammas only")
    c.add_argument("--qd-gammas", dest="qd_gammas", type=floats, default=[1000.0])
    q = sub.add_parser("planted")
    q.add_argument("--out", required=True)
    q.add_argument("--gammas", type=floats, default=[1000.0, 2000.0, 3000.0])
    q.add_argument("--rtols", type=floats, default=[1e-10, 1e-13])
    q.add_argument("--atol", type=float, default=1e-14)
    q.add_argument("--L", type=float, default=24.1)
    q.add_argument("--noise-ulp", dest="noise_ulp", type=float, default=0.0)
    q.add_argument("--noise-seeds", dest="noise_seeds", type=lambda x: [int(y) for y in x.split(",")], default=[0])
    k = sub.add_parser("check")
    k.add_argument("--dir", required=True, help="folder of the scipy*.jsonl files")
    k.add_argument("--crate-dir", dest="crate_dir", default=None, help="folder of the crate's rows_l5_*.jsonl (default --dir)")
    k.add_argument("--steps", required=True)
    k.add_argument("--raw", default=os.path.normpath(os.path.join(HERE, "..", "..", "..", "negative-mass-raw")))
    k.add_argument("--only", default=None)
    k.add_argument("--mutate", default=None)
    k.add_argument("--synthetic", action="store_true")
    k.add_argument("--jtable", default=None)
    pn = sub.add_parser("planes")
    pn.add_argument("--out", required=True)
    pn.add_argument("--steps", required=True)
    pn.add_argument("--jtable", default=None)
    pn.add_argument("--l", type=int, default=5)
    pn.add_argument("--gammas", type=floats, default=[3000.0])
    pn.add_argument("--variant", default="base")
    pn.add_argument("--plant", default="crate_j")
    pn.add_argument("--rtol", type=float, default=1e-13)
    pn.add_argument("--atol", type=float, default=1e-14)
    pn.add_argument("--extra-chunks", dest="extra_chunks", type=lambda x: [int(y) for y in x.split(",")], default=[0])
    jr = sub.add_parser("jround")
    jr.add_argument("--gammas", type=floats, default=[1000.0, 3000.0])
    jr.add_argument("--n", type=int, default=40)
    rp = sub.add_parser("report")
    rp.add_argument("--dir", required=True)
    rp.add_argument("--crate-dir", dest="crate_dir", default=None)
    rp.add_argument("--raw", default=os.path.normpath(os.path.join(HERE, "..", "..", "..", "negative-mass-raw")))
    t = sub.add_parser("star-steps")
    t.add_argument("out")
    jt = sub.add_parser("j-table")
    jt.add_argument("out")
    jt.add_argument("--l", type=int, default=5)
    fc = sub.add_parser("floor-cplanes")
    fc.add_argument("--out-dir", dest="out_dir", required=True)
    fc.add_argument("--l", type=int, required=True)
    fc.add_argument("--gamma", type=float, required=True)
    fc.add_argument("--name", required=True, choices=sorted(FL["ENS"]))
    fr = sub.add_parser("floor-run")
    fr.add_argument("--out-dir", dest="out_dir", required=True)
    fr.add_argument("--steps", required=True)
    fr.add_argument("--jtable", required=True)
    fr.add_argument("--l", type=int, required=True)
    fr.add_argument("--gamma", type=float, required=True)
    fr.add_argument("--name", required=True, choices=sorted(FL["ENS"]))
    fr.add_argument("--extra-chunks", dest="extra_chunks", type=int, required=True)
    fr.add_argument("--max-seconds", dest="max_seconds", type=float, default=2700)
    fr.add_argument("--record-blas", dest="record_blas", action="store_true", help="also write the BLAS, kernel and machine beside the record (floor_*_e<e>.blas.json)")
    fk = sub.add_parser("floor-check")
    fk.add_argument("--dir", required=True, help="folder of the floor_*.jsonl files")
    fk.add_argument("--raw", required=True, help="the raw root (I114-win, I187-mac, I196-mac)")
    fk.add_argument("--crate-dir", dest="crate_dir", default=None, help="folder of the crate's rows_l{l}_dd.jsonl (default raw/I187-mac/jsonl)")
    fk.add_argument("--steps", default=None)
    fk.add_argument("--jtable5", default=None)
    fk.add_argument("--jtable6", default=None)
    fk.add_argument("--only", default=None)
    fk.add_argument("--mutate", default=None)
    ak = sub.add_parser("a6-check")
    ak.add_argument("--dir", required=True, help="folder of the new floor_*.jsonl and cplanes_*.json files (l = 6, gamma = 1000; and S5)")
    ak.add_argument("--dir271", required=True, help="folder of #271's floor_*.jsonl and cplanes_*.json files")
    ak.add_argument("--repro", default=None, help="folder of the rebuilt controls (cplanes and floor_ of (5, 1000, base), the regenerated j-table and star steps)")
    ak.add_argument("--s5b", default=None, help="folder of the extra (5, 1000, base) realizations e = 8 .. 23 (information)")
    ak.add_argument("--s12", default=None, help="folder of the (6, 12000, base) realizations rerun on this machine (information)")
    ak.add_argument("--steps", default=None)
    ak.add_argument("--jtable6", default=None)
    ak.add_argument("--only", default=None)
    ak.add_argument("--mutate", default=None)
    sub.add_parser("blas-info")
    bk = sub.add_parser("blas-check")
    bk.add_argument("--raw", required=True, help="the raw root (I686-negative-mass-sprite1, I271-negative-mass-sprite2)")
    bk.add_argument("--dir", default=None, help="the dh170 folder: repro, hsw_l5, hsw_l6, nhm_l5, nhm_l6")
    bk.add_argument("--mac", default=None, help="the Mac folder: acc_l5, acc_l6")
    bk.add_argument("--pin", action="store_true", help="start fresh processes under OPENBLAS_CORETYPE and read the kernel from their libraries")
    bk.add_argument("--only", default=None)
    bk.add_argument("--mutate", default=None)
    a = ap.parse_args()
    if a.cmd == "blas-info":
        run_blas_info(a)
        return
    if a.cmd == "blas-check":
        run_blas_check(a)
        return
    if a.cmd == "a6-check":
        run_a6_check(a)
        return
    if a.cmd.startswith("floor-"):
        if a.cmd == "floor-cplanes":
            run_floor_cplanes(a)
        elif a.cmd == "floor-run":
            JTABLE_PATH[0] = a.jtable
            run_floor(a)
        else:
            run_floor_check(a)
        return
    if a.cmd == "scipy":
        JTABLE_PATH[0] = a.jtable
        run_cases(a)
    elif a.cmd == "planes":
        JTABLE_PATH[0] = a.jtable
        run_planes(a)
    elif a.cmd == "jround":
        run_jround(a)
    elif a.cmd == "report":
        run_report(a)
    elif a.cmd == "check":
        run_checks(a)
    elif a.cmd == "crate":
        run_crate(a)
    elif a.cmd == "planted":
        run_planted(a)
    elif a.cmd == "j-table":
        import taylor_polar as TP
        res = TP.rust("jtable", l=a.l, rmin=5e-4, rmax=34.7, **TP.star_kw())
        with open(a.out, "w") as fp:
            for o in res:
                fp.write(json.dumps(o) + "\n")
        print(f"wrote {a.out}: {res[0]['steps']} table steps, {len(res[0]['pattern'])} entries, linear defect {res[0]['linear_defect']:.1e}")
    elif a.cmd == "star-steps":
        import taylor_polar as TP
        kw = TP.star_kw()
        res = TP.rust("starsteps", rend=62.0, **kw)
        with open(a.out, "w") as fp:
            for o in res:
                fp.write(json.dumps(o) + "\n")
        print(f"wrote {a.out}: {len(res) - 1} steps to r = {res[0]['r_end']}")


if __name__ == "__main__":
    main()
