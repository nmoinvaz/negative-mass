#!/usr/bin/env python3
"""The ghost sector's test field with angular momentum l in double-double (issue #350), on choptuik-large-d's critical solution.

The determinant is the Rust crate `ghost_dd/` (a copy of CLD's `hp/modecount_cx` test field with the angular term
-(L/2) c a^2 q in the p equation and +(L/2) c a^2 q in the m equation, L = l (l + n - 1), the unknowns (q, y = p + m)), built
against a pinned extract of CLD's hp/ (`negative-mass-i350-cld`, 794247c8). This script only drives it. CLD's own python
(`modecount_common.setup`, `modecount_wind.count`) is imported read-only from the extract, so run it with CLD's interpreter:

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd.py STATE.npz [--M=N] [--threads=2] --ell=1 COMMAND

COMMANDS (one or more):
  --det=RE,IM            one determinant (--cld: also CLD's test_det; --mutate=NAME a breakage of the Rust code)
  --scan=LO,HI,H         the real axis: ln|det|, sign; sign changes are refined by Illinois (--tol=1e-12)
  --control0=RE,IM;...   l = 0 against CLD at the given rates: (p, m) form bit for bit, (q, y) form up to det T
  --flat                 flat-space blocks: psi = r^l (lambda = -l) through the centre, a Taylor and the horizon block
  --count --boxes=B0 --aLL=.. [--plant=RE+IMj ...]   the argument-principle count of CLD's modecount_wind.count
  --floor=RE,IM;...      CLD #838's test: every matrix entry moved by a random relative 2^-106, sign of Re det kept?
"""
import cmath
import hashlib
import json
import math
import os
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ARCH = os.environ.get("CLDARCH", os.path.join(os.path.dirname(ROOT), "negative-mass-i350-cld"))
MUT = {"noL": 1, "signL": 2, "signT": 3, "noqrec": 4, "noterm": 5}


def parse(argv):
    args = [a for a in argv if not a.startswith("--")]
    opts = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            opts.setdefault(k, []).append(v if v else "1")
    return args, {k: v[-1] for k, v in opts.items()}, opts


def boot():
    sys.path[:0] = [os.path.join(HERE, "ghost_dd", "build", "ghost_dd"), os.path.join(HERE, "ghost_dd", "build", "cld"),
                    os.path.join(ARCH, "hp")]


def sha1(p, n=12):
    return hashlib.sha1(open(p, "rb").read()).hexdigest()[:n]


def envline(state):
    """pin, commits and digests of everything a job ran on (one line, as the logs' `-- env:`)"""
    import glob
    def git(*a):
        return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
    pin = open(os.path.join(ARCH, "PIN.txt")).read().split()[0] if os.path.exists(os.path.join(ARCH, "PIN.txt")) else "?"
    so = {os.path.basename(p): sha1(p) for p in glob.glob(os.path.join(HERE, "ghost_dd", "build", "*", "*.so"))}
    try:
        import hpkernel
        hk = glob.glob(os.path.join(os.path.dirname(hpkernel.__file__), "*.so"))
        so["hpkernel"] = sha1(hk[0]) if hk else "?"
    except Exception:
        pass
    return json.dumps(dict(cld_pin=pin, crate_commit=git("rev-parse", "--short", "HEAD"),
                           crate_dirty=git("status", "--short", "notes/wormhole_next/ghost_dd", "notes/wormhole_next/ghost_dd.py"),
                           so=so, state=os.path.basename(state), state_sha1=sha1(state),
                           wind=sha1(os.path.join(ARCH, "hp", "modecount_wind.py")),
                           common=sha1(os.path.join(ARCH, "hp", "modecount_common.py")),
                           python=sys.version.split()[0], time=time.strftime("%Y-%m-%d %H:%M:%S")))


def make_gd(st, threads, kt=None, kc=None, ks=None, n_shift=0.0):
    """the crate's CSolver on the layout and segment plan of CLD's setup (as modecount_common.build_pair)"""
    import ghostdd
    import mpmath as mp
    from hpkernel.driver import dmat_odd, phase_weights, plow_odd, dd_from_mp
    D, M, meta = st.meta["D"], st.M, st.meta
    with mp.workdps(40):
        nh, nl = dd_from_mp([mp.mpf(D) - 2 + mp.mpf(n_shift)])
    dh, dl = dmat_odd(M)
    ph, pl = phase_weights(M)
    a = b = None
    if st.kf:
        a, b = plow_odd(M, st.kf)
    return ghostdd.CSolver(M, float(nh[0]), float(nl[0]), dh, dl, ph, pl, list(meta["nodes"]), st.s.get_segs(),
                            kt or meta.get("kt", 36), kc or meta.get("kc", 420), ks or meta.get("ks", 100), threads, a, b, None)


class Det:
    """det of the test field at l with the Rust crate: __call__(re, im) -> (ln|det|, arg, pmin, pmax)"""

    def __init__(self, st, gd, ell, qy=None, mutate=0):
        self.st, self.gd, self.ell, self.qy, self.mutate = st, gd, ell, qy, mutate

    def __call__(self, re, im=0.0):
        return self.gd.test_det(self.st.zh, self.st.zl, float(re), float(im), 0.0, 0.0, 1, self.ell, self.qy, self.mutate)


def det_T(st, lam):
    """ln det T(lam) = sum over the odd harmonics k, |k| < M, of ln(lam + i omega k): the eigenvalues of omega D are i omega k"""
    import mpmath as mp
    mp.mp.dps = 40
    M = st.M
    delta = mp.mpf(float(st.zh[-1])) + mp.mpf(float(st.zl[-1]))
    om = 2 * mp.pi / delta
    s = mp.mpc(0)
    for k in range(-(M - 1), M, 2):
        s += mp.log(mp.mpc(lam.real, lam.imag) + 1j * om * k)
    return float(s.real), float(s.imag)


def check_dmat(st):
    """the spectrum of D is i k, k odd, |k| < M: the premise of det_T"""
    import numpy as np
    from hpkernel.driver import dmat_odd
    dh, dl = dmat_odd(st.M)
    ev = np.sort(np.linalg.eigvals(np.asarray(dh) + np.asarray(dl)).imag)
    ref = np.arange(-(st.M - 1), st.M, 2, dtype=float)
    return float(np.abs(ev - ref).max())


def cmd_control0(st, gd, rates, log, shift=0.0, same_kt=True):
    """l = 0 against CLD at the given rates. (p, m) form: equal to the last bit. (q, y) form: the ratio to CLD's
    determinant is det T(lambda) times a constant, so ln|ratio| - ln|det T| and its phase must not vary with lambda."""
    ok = True
    d_pm = Det(st, gd, 0, qy=False)
    d_qy = Det(st, gd, 0, qy=True)
    log(f"  spectrum of D: max |eig - i k| = {check_dmat(st):.2e}")
    rows = []
    for (re, im) in rates:
        t0 = time.time()
        c = st.c.test_det(st.zh, st.zl, float(re) + shift, float(im), 0.0, 0.0, 1)
        t1 = time.time()
        a = d_pm(re, im)
        t2 = time.time()
        b = d_qy(re, im)
        t3 = time.time()
        lt, at = det_T(st, complex(re, im))
        eq = (a == c) if same_kt else None
        ok &= (eq is not False) and (eq is not None or True)
        rows.append((re, im, c, a, b, lt, at))
        log(f"  lam = {re:+.4f}{im:+.4f}i: CLD ln|det| {c[0]:.12f} arg {c[1]:+.9f} | (p,m) {a[0]:.12f} {a[1]:+.9f} "
            f"{'EQUAL' if eq else ('DIFFERENT' if eq is False else 'not compared (kt differs)')} | (q,y) {b[0]:.12f} {b[1]:+.9f} | ln|det T| {lt:.12f} | {t1 - t0:.1f} s CLD, "
            f"{t2 - t1:.1f} s (p,m), {t3 - t2:.1f} s (q,y)")
    # the ratio is taken to the crate's own (p, m) form at the same kt (= CLD's where kt is the state's: the equality above)
    d_la = [r[4][0] - r[3][0] - r[5] for r in rows]
    d_ar = [(r[4][1] - r[3][1] - r[6] + math.pi) % (2 * math.pi) - math.pi for r in rows]
    # the phase constant may be 0 or pi (sign); compare modulo pi
    d_ar = [((x + math.pi / 2) % math.pi) - math.pi / 2 for x in d_ar]
    sp_la = max(d_la) - min(d_la)
    sp_ar = max(d_ar) - min(d_ar)
    nd = [r[4][0] - r[3][0] for r in rows]
    log(f"  the control's mutation (det T left out): ln|(q,y) / (p,m)| spread {max(nd) - min(nd):.2e}")
    log(f"  (q,y) / (p,m) / det T: ln|.| = {d_la[0]:.12f} (spread {sp_la:.2e}), arg mod pi = {d_ar[0]:+.9f} (spread {sp_ar:.2e})")
    return ok, sp_la, sp_ar


def flat_z(st):
    """the flat-space background in the layout of st: p = m = 0, a = c = 1, a huge period (omega D ~ 0, so T = lambda)"""
    import numpy as np
    M, K = st.M, len(st.meta["nodes"])
    z = np.zeros(len(st.zh))
    z[M:2 * M] = 1.0
    for i in range(K):
        o = 2 * M + 4 * M * i
        z[o + 2 * M:o + 4 * M] = 1.0
    z[3 * M + 4 * M * K:4 * M + 4 * M * K] = 1.0
    z[-1] = 1e30
    return z, np.zeros_like(z)


def cmd_flat(st, gd, ell, mutate, log):
    """psi = r^l is static in flat space: in these variables q = x^l, y = l x^l at lambda = -l. Every block of the crate must
    map a start on it to the same function at the block's end. Returns the largest error (ln relative, in units of the result)."""
    import mpmath as mp
    import numpy as np
    mp.mp.dps = 40
    M, K = st.M, len(st.meta["nodes"])
    nodes = st.meta["nodes"]
    segs = st.s.get_segs()
    zh, zl = flat_z(st)
    ones, zeros = np.ones(M), np.zeros(M)
    worst, per = 0.0, []

    def pw(x):
        return mp.mpf(float(x)) ** ell

    def err(out, xe):
        q = [mp.mpf(float(h)) + mp.mpf(float(l)) for h, l in zip(out[0][0], out[0][1])]
        y = [mp.mpf(float(h)) + mp.mpf(float(l)) for h, l in zip(out[1][0], out[1][1])]
        eq, ey = max(abs(v - pw(xe)) for v in q), max(abs(v - ell * pw(xe)) for v in y)
        return float(max(eq, ey) / max(pw(xe), mp.mpf("1e-300")))

    lam = -float(ell)
    # the centre: q_l = 1
    o = gd.block_apply(zh, zl, lam, 0.0, 0, [(ones, zeros, zeros, zeros)], 1, ell, True, mutate)
    per.append(("centre", err(o, nodes[0])))
    # a Taylor block: start on the function at its first point
    for b in (1, K - 1):
        if not (1 <= b < K):
            continue
        xs = segs[b - 1]
        qin = np.full(M, float(pw(xs[0])))
        yin = np.full(M, float(ell * pw(xs[0])))
        # the start values to double-double: q = x^l is not a double in general; split into hi and lo
        qh = np.full(M, float(pw(xs[0]))); ql = np.full(M, float(pw(xs[0]) - mp.mpf(float(pw(xs[0])))))
        yh = np.full(M, float(ell * pw(xs[0]))); yl = np.full(M, float(ell * pw(xs[0]) - mp.mpf(float(ell * pw(xs[0])))))
        o = gd.block_apply(zh, zl, lam, 0.0, b, [(qh, ql, zeros, zeros), (yh, yl, zeros, zeros)], 1, ell, True, mutate)
        per.append((f"taylor {b} ({xs[0]:.4f} -> {xs[-1]:.4f})", err(o, xs[-1])))
    # the horizon: q_h = 1. At lambda = -l the horizon series' solves are singular (kappa_kk + lambda = 0 at kk = l - 1 + n / 2)
    # when n is even, so this block is run at n + 0.37: the static solution exists for every n
    gd2 = make_gd(st, 1, n_shift=0.37)
    o = gd2.block_apply(zh, zl, lam, 0.0, K, [(ones, zeros, zeros, zeros)], 1, ell, True, mutate)
    per.append(("horizon (n + 0.37)", err(o, nodes[K - 1])))
    for name, e in per:
        log(f"    flat l = {ell}, {name}: max relative error {e:.2e}")
        worst = max(worst, e)
    return worst


def cmd_floor(st, gd, ell, qy, mutate, points, log, draws=10, seed=1, rel=2.0 ** -106):
    """CLD #838's test of the double-double floor: every entry of the matrix (real and imaginary part, hi + lo) moved by a random
    relative `rel` (uniform in +-rel), the determinant of the moved matrix by the same complex LU (`cdet`). Per point: the
    unmoved cdet against test_det (the same value), then the draws; reports the sign flips of Re det (real points) and the
    largest changes of ln|det| and of the phase. Returns the number of draws whose sign of Re det differs from the unmoved one."""
    import numpy as np
    import ghostdd
    rng = np.random.default_rng(seed)
    total_flips = 0
    for (re, im) in points:
        t0 = time.time()
        ref = gd.test_det(st.zh, st.zl, float(re), float(im), 0.0, 0.0, 1, ell, qy, mutate)
        rh, rl, ih, il = gd.test_matrix(st.zh, st.zl, float(re), float(im), 1, ell, qy, mutate)
        c0 = ghostdd.cdet(rh, rl, ih, il)
        flips, dla, dph = 0, 0.0, 0.0
        s0 = math.cos(c0[1]) > 0
        for d in range(draws):
            h, l, hi_, li_ = [], [], [], []
            out = []
            for hi, lo in ((rh, rl), (ih, il)):
                r = rng.uniform(-1.0, 1.0, size=hi.shape)
                lo2 = lo + hi * (rel * r)
                s = hi + lo2
                e = lo2 - (s - hi)
                out += [s, e]
            v = ghostdd.cdet(out[0], out[1], out[2], out[3])
            flips += (math.cos(v[1]) > 0) != s0
            dla = max(dla, abs(v[0] - c0[0]))
            dph = max(dph, abs(math.remainder(v[1] - c0[1], 2 * math.pi)))
        total_flips += flips
        log(f"  floor at {re:+.9f}{im:+.4f}i: test_det ln|det| {ref[0]:.9f} arg {ref[1]:+.9f}; cdet (unmoved) {c0[0]:.9f} {c0[1]:+.9f}; "
            f"{draws} draws of relative {rel:.1e}: sign flips {flips}, max |d ln|det|| {dla:.2e}, max |d arg| {dph:.2e}"
            + (f", sensitivity |d ln|det||/rel {dla / rel:.2e}" if dla > 0 else f", |d ln|det|| below the resolution of the output (ulp {abs(math.ulp(ref[0])):.1e})")
            + f" ({time.time() - t0:.0f} s)")
    return total_flips


def cmd_sercheck(st, threads, det, rates, log, dkc=20, dks=50, kc0=None, ks0=None):
    """the determinant with the layout's series orders against kc + dkc and ks + dks (and the same kt): |d ln|det||, |d arg|.
    kc0, ks0 override the layout's (the control: a deliberately short series)"""
    meta = dict(st.meta)
    if kc0:
        meta["kc"] = kc0
    if ks0:
        meta["ks"] = ks0
    gd2 = make_gd(st, threads, kc=meta.get("kc", 420) + dkc, ks=meta.get("ks", 100) + dks)
    det2 = Det(st, gd2, det.ell, det.qy, det.mutate)
    worst = 0.0
    for (re, im) in rates:
        a, b = det(re, im), det2(re, im)
        d1, d2 = abs(a[0] - b[0]), abs(math.remainder(a[1] - b[1], 2 * math.pi))
        worst = max(worst, d1, d2)
        log(f"  series orders at {re:+.4f}{im:+.4f}i: ln|det| {a[0]:.12f} -> {b[0]:.12f} (kc {meta.get('kc')} -> {meta.get('kc', 420) + dkc}, "
            f"ks {meta.get('ks')} -> {meta.get('ks', 100) + dks}): |d ln|det|| {d1:.2e}, |d arg| {d2:.2e}")
    return worst


def sgn(v):
    return 1.0 if math.cos(v[1]) > 0 else -1.0


def cmd_zero(det, lo, hi, tol, log, plant=None):
    """a real zero in (lo, hi): Illinois on sign(det) |det| e^{-k x}, k the slope of ln|det| over the bracket (ghost_mu.py's
    finder: det grows like e^{~300 x}). The determinant is real on the real axis (|sin arg| is checked). Returns (root, width,
    evaluations)."""
    nev = [0]

    def ev(x):
        v = det(x)
        nev[0] += 1
        if abs(math.sin(v[1])) > 1e-6:
            log(f"  warning: det not real at {x}: arg {v[1]}")
        la, sg = v[0], sgn(v)
        if plant is not None:
            d = x - plant
            la, sg = (la + math.log(abs(d)) if d != 0 else -math.inf), sg * (1.0 if d > 0 else -1.0)
        log(f"    {x:+.12f}: ln|det| {la:+.6f} sign {sg:+.0f}")
        return la, sg

    la, sa = ev(lo)
    lb, sb = ev(hi)
    if sa == sb:
        raise ValueError(f"no sign change in ({lo}, {hi})")
    a, b = lo, hi
    k = (lb - la) / (b - a)
    f = lambda x, v: v[1] * math.exp(v[0] - la - k * (x - a))
    va, vb = (la, sa), (lb, sb)
    fa, fb = f(a, va), f(b, vb)
    side = 0
    for it in range(80):
        c = (a * fb - b * fa) / (fb - fa)
        vc = ev(c)
        fc = f(c, vc)
        if fc == 0.0:
            a = b = c
            break
        if fc * fb > 0:
            b, fb = c, fc
            if side == -1:
                fa *= 0.5
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb *= 0.5
            side = 1
        if abs(b - a) < tol:
            break
    return 0.5 * (a + b), abs(b - a), nev[0]


def cmd_count(st, det, opts, plants, log):
    """the argument-principle count of CLD's modecount_wind.count on the crate's determinant, with planted zeros"""
    from modecount_wind import count
    from modecount_common import horizon_poles
    data = opts["data"]
    os.makedirs(data, exist_ok=True)
    tag = opts["tag"]
    run = tag + "".join(f"_plant{p.real:g}{p.imag:+g}j" + ("" if pair else "u") for p, pair in plants)
    raw_path = os.path.join(data, f"{tag}_raw.jsonl")
    raw = {}
    if os.path.exists(raw_path):
        for line in open(raw_path):
            r = json.loads(line)
            raw[(r["re"], r["im"])] = r
    rf = open(raw_path, "a")
    fn_sec = [0.0]

    def det_fn(re, im):
        if (re, im) not in raw:
            t0 = time.time()
            la, arg, pmin, pmax = det(re, im)
            fn_sec[0] = time.time() - t0
            r = dict(re=re, im=im, lnabs=la, arg=arg, pmin=pmin, pmax=pmax, sec=round(fn_sec[0], 2))
            raw[(re, im)] = r
            rf.write(json.dumps(r) + "\n")
            rf.flush()
        r = raw[(re, im)]
        la, arg = r["lnabs"], r["arg"]
        lam = complex(re, im)
        for p, pair in plants:
            f = cmath.log(lam - p) + (cmath.log(lam - p.conjugate()) if pair else 0)
            la, arg = la + f.real, arg + f.imag
        return la, arg, r["pmin"], r["pmax"]

    c1 = (st.n - 1) * (1 - st.a_h ** 2)
    info = dict(D=st.D, M=st.M, omega=st.omega, lam_g=st.lam_g, lam_f=2.0, l=det.ell, kf=st.kf, state=opts["state"],
                solver="ghost_dd (double-double, Rust)", plants=[[p.real, p.imag, bool(pair)] for p, pair in plants], mutate=det.mutate,
                layout=dict(M=st.M, K=len(st.meta["nodes"]), nodes=list(st.meta["nodes"])))
    poles = [p for _, p in horizon_poles(st)]
    copts = {k: opts[k] for k in ("aLL", "aL", "aR", "a1", "a2", "h0", "tol", "Im2", "alias") if k in opts}
    if opts.get("mutate") in ("flat", "nocorner"):
        copts["mutate"] = opts["mutate"]       # count's own breakages of its edge sampling (modecount_wind.py)
    copts.update(data=data, cache=run)
    logf = open(os.path.join(data, f"{run}.log"), "a")

    def log2(m):
        log(m)
        logf.write(m + "\n")
        logf.flush()

    log2(f"=== {time.strftime('%Y-%m-%d %H:%M:%S')} count: D {st.D}, M {st.M}, l {det.ell}, omega {st.omega:.6f}"
         + (f"; planted (zero, with its conjugate)" + str([(p, pair) for p, pair in plants]) if plants else ""))
    boxes = opts["boxes"].split(",") if "boxes" in opts else None
    return count(det_fn, info, poles, copts, log2, run, os.path.join(data, "results.jsonl"), expected=[], boxes_only=boxes)


def cmd_zeros(st, det, opts, plants, log):
    """CLD's modecount_test_zeros.find (Delves-Lyness power sums from the boundary of a box, Newton polish) on the crate's
    determinant: where a count finds zeros, this says where they are. The candidate poles are multiplied out as in count."""
    from modecount_test_zeros import find, wrap
    from modecount_common import horizon_poles
    r0, r1 = (float(v) for v in opts["re"].split(","))
    i0, i1 = (float(v) for v in opts["im"].split(","))
    box = (r0, r1, i0, i1)
    panel, ng, tol = float(opts.get("panel", 0.1)), int(opts.get("gl", 8)), float(opts.get("tol", math.pi / 4))
    data = opts["data"]
    os.makedirs(data, exist_ok=True)
    tag = opts["tag"]
    raw_path = os.path.join(data, f"{tag}_raw.jsonl")
    raw = {}
    if os.path.exists(raw_path):
        for line in open(raw_path):
            r = json.loads(line)
            raw[(r["re"], r["im"])] = r
    rf = open(raw_path, "a")
    ymax = max(abs(i0), abs(i1))
    Q = [p for _, p in horizon_poles(st) if abs(p.imag) < ymax + 3 * st.omega]
    nev = [0, 0.0]
    t0 = time.time()

    def lng(lam):
        key = (float(lam.real), float(lam.imag))
        if key not in raw:
            t = time.time()
            la, arg, pmin, pmax = det(key[0], key[1])
            r = dict(re=key[0], im=key[1], lnabs=la, arg=arg, pmin=pmin, pmax=pmax, sec=round(time.time() - t, 2))
            raw[key] = r
            rf.write(json.dumps(r) + "\n")
            rf.flush()
            nev[0] += 1
            nev[1] += time.time() - t
            if nev[0] % 10 == 0:
                log(f"    {nev[0]} evaluations, {nev[1] / nev[0]:.1f} s each")
        r = raw[key]
        for pz in plants:
            if lam in (pz, pz.conjugate()):
                return complex(-math.inf, 0.0)
        v = complex(r["lnabs"], r["arg"]) + sum(cmath.log(lam - p) for p in Q)
        for pz in plants:
            v += cmath.log(lam - pz) + cmath.log(lam - pz.conjugate())
        return complex(v.real, wrap(v.imag))

    log(f"zeros in the box Re {r0} .. {r1}, Im {i0} .. {i1} (panels <= {panel}, {ng} nodes, tol {tol:.3f}, planted {plants}, "
        f"{len(Q)} candidate poles multiplied out)")
    rec, fails = find(lng, box, panel, ng, tol, log=log, plant=plants[0] if plants else None, poles=Q)
    rec.update(state=opts["state"], D=st.D, M=st.M, ell=det.ell, evaluations=nev[0], sec=round(time.time() - t0, 1), fails=fails,
               plants=[[q.real, q.imag] for q in plants], time=time.strftime("%Y-%m-%d %H:%M:%S"))
    with open(os.path.join(data, "zeros.jsonl"), "a") as fo:
        fo.write(json.dumps(rec) + "\n")
    log(f"{nev[0]} new evaluations, {time.time() - t0:.0f} s; " + ("PASS" if not fails else "FAIL: " + "; ".join(fails)))
    return 1 if fails else 0


def cmd_polish(st, det, z0, opts, log):
    """Newton on det (CLD's `polish`: the step -g / g' with g' by the central difference at h = 1e-7, on ln g) from z0; the
    candidate poles are multiplied out. Returns (zero, status, iterations, last step)."""
    from modecount_test_zeros import polish, wrap
    from modecount_common import horizon_poles
    Q = [p for _, p in horizon_poles(st) if abs(p.imag) < abs(z0.imag) + 3 * st.omega]
    data = opts["data"]
    os.makedirs(data, exist_ok=True)
    raw_path = os.path.join(data, f"{opts['tag']}_raw.jsonl")
    raw = {}
    if os.path.exists(raw_path):
        for line in open(raw_path):
            r = json.loads(line)
            raw[(r["re"], r["im"])] = r
    rf = open(raw_path, "a")

    def lng(lam):
        key = (float(lam.real), float(lam.imag))
        if key not in raw:
            t = time.time()
            la, arg, pmin, pmax = det(key[0], key[1])
            r = dict(re=key[0], im=key[1], lnabs=la, arg=arg, pmin=pmin, pmax=pmax, sec=round(time.time() - t, 2))
            raw[key] = r
            rf.write(json.dumps(r) + "\n")
            rf.flush()
        r = raw[key]
        v = complex(r["lnabs"], r["arg"]) + sum(cmath.log(lam - p) for p in Q)
        return complex(v.real, wrap(v.imag))

    z, status, its, last = polish(lng, z0)
    log(f"polish from {z0}: zero {z.real:+.13f} {z.imag:+.13f}i, {status} in {its} iterations (last step {last:.1e}), moved {abs(z - z0):.2e}")
    with open(os.path.join(data, "polish.jsonl"), "a") as fo:
        fo.write(json.dumps(dict(state=opts["state"], D=st.D, M=st.M, ell=det.ell, kt=opts.get("kt"), start=[z0.real, z0.imag],
                                 zero=[z.real, z.imag], status=status, iterations=its, last_step=last, tag=opts["tag"],
                                 time=time.strftime("%Y-%m-%d %H:%M:%S"))) + "\n")
    return z, status


def main():
    boot()
    args, opts, multi = parse(sys.argv[1:])
    state = args[0]
    threads = int(opts.get("threads", 2))
    ell = int(opts.get("ell", 0))
    mutate = MUT[opts["mutate"]] if "mutate" in opts else 0
    t0 = time.time()

    def log(m):
        print(m, flush=True)

    print("-- env: " + envline(state), flush=True)
    from modecount_common import setup
    st = setup(state, M=int(opts["M"]) if "M" in opts else None, threads=threads, log=log)
    kt = int(opts["kt"]) if "kt" in opts else None
    det_qy = True if "qy" in opts else ell > 0
    gd = make_gd(st, threads, kt=kt)
    print(f"D {st.D} M {st.M} K {st.K} |F| {st.F:.1e} Delta {st.Delta:.12f} omega {st.omega:.9f} ell {ell} qy {det_qy} mutate {opts.get('mutate')} kt {kt or st.meta.get('kt', 36)} "
          f"threads {threads} (setup {time.time() - t0:.0f} s)", flush=True)
    rc = 0
    det = Det(st, gd, ell, True if "qy" in opts else None, mutate)
    if "det" in opts:
        re, im = (float(v) for v in opts["det"].split(","))
        t = time.time()
        v = det(re, im)
        print(f"det({re}, {im}) = ln|det| {v[0]:.12f} arg {v[1]:+.12f} pmin {v[2]:.3e} pmax {v[3]:.3e}  {time.time() - t:.1f} s", flush=True)
        if "cld" in opts:
            c = st.c.test_det(st.zh, st.zl, re, im, 0.0, 0.0, 1)
            print(f"  CLD: ln|det| {c[0]:.12f} arg {c[1]:+.12f}", flush=True)
    if "control0" in opts:
        rates = [tuple(float(x) for x in r.split(",")) for r in opts["control0"].split(";")]
        ok, sl, sa = cmd_control0(st, gd, rates, log, float(opts.get("shift", 0.0)), same_kt=(kt is None or kt == st.meta.get("kt", 36)))
        print(f"control0: (p,m) form equal to CLD: {ok}; (q,y) form: spread of ln|ratio / det T| {sl:.2e}, of phase {sa:.2e}", flush=True)
        rc |= 0 if ok and sl < 1e-9 and sa < 1e-9 else 1
    if "flat" in opts:
        worst = cmd_flat(st, gd, ell, mutate, log)
        print(f"flat: worst relative error {worst:.2e} (limit 1e-25)", flush=True)
        rc |= 0 if worst < 1e-25 else 1
    if "scan" in opts:
        lo, hi, h = (float(v) for v in opts["scan"].split(","))
        n = int(round((hi - lo) / h))
        for i in range(n + 1):
            x = lo + i * h
            la, arg, pmin, pmax = det(x)
            print(f"  {x:+.6f} ln|det| {la:+.5f} sign {1 if math.cos(arg) > 0 else -1:+d} arg {arg:+.5f} pmin {pmin:.2e}", flush=True)
    if "zero" in opts:
        lo, hi = (float(v) for v in opts["zero"].split(","))
        try:
            root, width, nev = cmd_zero(det, lo, hi, float(opts.get("tol", 1e-12)), log,
                                        plant=float(opts["zplant"]) if "zplant" in opts else None)
        except ValueError as e:
            print(f"zero search failed: {e}", flush=True)
            print("exit 1", flush=True)
            sys.exit(1)
        ref = float(opts["ref"]) if "ref" in opts else None
        print(f"zero {root:.13f} (width {width:.1e}, {nev} evaluations)" + (f"; reference {ref:.13f}, difference {root - ref:+.2e}" if ref is not None else ""), flush=True)
        if ref is not None:
            rc |= 0 if abs(root - ref) <= 1e-9 else 1
    if "edges" in opts:
        # the left edge by the rule of #36's README section 5: the point of (mu_0 - 0.08, mu_0 - 0.03) farthest from the real
        # parts of the candidate poles (CLD's `far`), and the nearest pole real part
        import numpy as np
        from modecount_common import horizon_poles
        mu0 = float(opts["edges"])
        poles = [p for _, p in horizon_poles(st)]
        pre = sorted(set(p.real for p in poles if abs(p.imag) < 1.5 * st.omega + 0.5 * st.omega))
        cands = np.linspace(mu0 - 0.08, mu0 - 0.03, 201)
        dd_ = [min([abs(x - a) for a in pre] + [9.0]) for x in cands]
        aLL = float(cands[int(np.argmax(dd_))])
        cl = np.linspace(0.08, 0.3, 201)
        dl = [min([abs(x - a) for a in pre] + [9.0]) for x in cl]
        aL = float(cl[int(np.argmax(dl))])
        print(f"edges: mu0 {mu0}, aLL {aLL:.4f} (nearest pole real part {max(dd_):.3f} away), aL {aL:.4f} ({max(dl):.3f} away), "
              f"omega {st.omega:.6f}, omega/2 {st.omega / 2:.4f}, pole real parts {[round(p, 4) for p in pre[:14]]}", flush=True)
    if "sercheck" in opts:
        rates = [tuple(float(x) for x in r.split(",")) for r in opts["sercheck"].split(";")]
        kc0, ks0 = (int(opts["kc"]) if "kc" in opts else None), (int(opts["ks"]) if "ks" in opts else None)
        if kc0 or ks0:
            det = Det(st, make_gd(st, threads, kt=kt, kc=kc0, ks=ks0), ell, det_qy if det_qy else None, mutate)
        w = cmd_sercheck(st, threads, det, rates, log, kc0=kc0, ks0=ks0)
        print(f"sercheck: worst change {w:.2e} (limit 1e-10)", flush=True)
        rc |= 0 if w < 1e-10 else 1
    if "floor" in opts:
        pts = [tuple(float(x) for x in r.split(",")) for r in opts["floor"].split(";")]
        flips = cmd_floor(st, gd, ell, det_qy, mutate, pts, log, draws=int(opts.get("draws", 10)), rel=float(opts["rel"]) if "rel" in opts else 2.0 ** -106)
        print(f"floor: {flips} sign flips in total", flush=True)
        rc |= 1 if flips else 0
    if "count" in opts:
        plants = [(complex(p.replace(" ", "")), True) for p in multi.get("plant", [])] \
            + [(complex(p.replace(" ", "")), False) for p in multi.get("plantu", [])]
        copts = dict(opts, state=os.path.basename(state))
        cmd_count(st, det, copts, plants, log)
    if "polish" in opts:
        re_, im_ = (float(v) for v in opts["polish"].split(","))
        z, status = cmd_polish(st, det, complex(re_, im_), dict(opts, state=os.path.basename(state)), log)
        rc |= 0 if status == "converged" else 1
    if "zeros" in opts:
        plants = [complex(p.replace(" ", "")) for p in multi.get("plant", [])]
        rc |= cmd_zeros(st, det, dict(opts, state=os.path.basename(state)), plants, log)
    print(f"exit {rc}  ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(rc)


if __name__ == "__main__":
    main()
