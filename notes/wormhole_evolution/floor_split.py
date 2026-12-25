#!/usr/bin/env python3
"""The offset of the float64 p*_h from the binary128 one, split into the data's rounding and the evolution's (#330; floor_split.md).

  python floor_split.py bisect --mode=dq --D=4 --k0=0 --k1=16 --out=DIR          # K brackets of one combination of arithmetic
  python floor_split.py controls --D=4 --parts=data,dd,qq --raw227=DIR --out=DIR  # D1, D2, Cd, Cq
  python floor_split.py planted                                                   # Ca
  python floor_split.py ulp --raw227=DIR --raw=DIR                                # diagnostics U and V: controls U0..U3 and their readings
  python floor_split.py analyze --raw227=DIR --raw=DIR                            # R, Ca, the controls, P1, A

Modes: qq, dd, dq, qd (data arithmetic then evolution arithmetic: d float64, q binary128), rq (data rounded once, binary128 evolution),
plant (qq with 2^-52 noise on every node), u64 and u128 (the rounded-once data moved by one ulp per value, --seed, evolved in float64 or
binary128), v64 and v128 (the same with dd's data as the base). aarch64 Linux only: np.longdouble is binary128 there.
"""
import argparse, glob, json, math, os, sys, tempfile, time
import numpy as np
import dn
import threshold
import extended_bisect as eb
from threshold import CRIT

LD = np.longdouble
SQ2 = math.sqrt(2.0)
MUT = None
X = {4: 34.0, 5: 18.0, 6: 15.0}                       # as the float64 runs of record
H = {4: 0.02, 5: 0.0070710678118654745, 6: 0.005}
K = {4: 16, 5: 8, 6: 8}
F_TAG = {4: "F", 5: "D5F", 6: "D6F"}
DD_TAG = {4: "f64", 5: "f64_D5", 6: "f64_D6"}
TOL = 1e-16
P1_RMS = 1.85e-14
MUTATIONS = ("data_b128", "data_f64", "noise_2m48", "noise_off", "drop_data", "evol_sign", "unmirrored")
SEEDS = (1, 2, 3, 4)
SEED = 0


def nodes_of(D):
    return int(round(X[D] / H[D]))


def data_f64(n, N, h, p):
    pulses, sym, eps = threshold.family("S", float(p))
    return dn.ellis_rays(n, N, h, pulses=pulses, symmetric=sym, eps=eps)


def data_b128(n, N, h, p):
    return eb.rays_ld(n, N, h, LD(p), dense=True)


def rounded(d):
    return dn.Data(d.n, d.eps, d.N, d.h, d.Sp.astype(np.float64), d.Sm.astype(np.float64), name=d.name + "_rounded")


def data_dq(n, N, h, p):
    return data_b128(n, N, h, p) if MUT == "data_b128" else data_f64(n, N, h, p)


def data_qd(n, N, h, p):
    return data_f64(n, N, h, p) if MUT == "data_f64" else rounded(data_b128(n, N, h, p))


def data_rq(n, N, h, p):
    return rounded(data_b128(n, N, h, p))


def data_ulp(n, N, h, p, seed, base=data_rq):
    """base's data with r and phi moved by one ulp past node 0, by a pattern of the seed and the node, the same magnitude move on both rays."""
    d = base(n, N, h, p)
    if not seed:
        return d
    away = np.random.default_rng(seed).integers(0, 2, size=(2, 2, 20001)).astype(bool)      # (ray, r or phi, node)
    for ray, U in enumerate((d.Sp, d.Sm)):
        for row, q in enumerate((0, 2)):
            x = U[q, 1:]
            up = away[ray if MUT == "unmirrored" else 0, row, 1:U.shape[1]]
            moved = np.where(up, np.nextafter(x, np.copysign(np.inf, x)), np.nextafter(x, 0.0))
            U[q, 1:] = np.where(x == 0, x, moved)
    return d


def evolve64(d, p):
    """threshold.point on given data."""
    t0 = time.time()
    res = dn.evolve(d, stop=True, store=False, tol=CRIT["trap_tol"], rexp=CRIT["rexp"], rcut=CRIT["rcut"], fcut=CRIT["fcut"])
    ev = res.events
    out = dict(A=p, fate=0, T=None, j=None, i=None)
    if ev:
        key = next(iter(ev))
        out.update(fate=-1 if key == "collapse" else 1, T=dn.event_time(res, key)[2], j=int(ev[key][0]), i=int(ev[key][1]))
    out["secs"] = round(time.time() - t0, 3)
    return out


class Quad:
    """eb.Runner's row cap and retry, in binary128, with the data from make(n, Nc, h, p)."""

    def __init__(self, n, h, make, wcol=40, tmax0=8.0, jmax=5000):
        self.n, self.h, self.make, self.wcol, self.tmax, self.jmax = n, h, make, wcol, tmax0, jmax

    def __call__(self, p):
        t0 = time.time()
        while True:
            Jc = min(self.jmax, int(1.12 * (self.tmax + 1.5) / (SQ2 * self.h)) + 40)
            o = eb.sweep(self.make(self.n, Jc + self.wcol, self.h, p), Jc, LD)
            if o["fate"] != 0 or Jc >= self.jmax:
                break
            self.tmax *= 1.4
        if o["fate"]:
            self.tmax = max(self.tmax, o["T"])
        return dict(A=p, fate=o["fate"], T=o["T"], j=o["j"], i=o["i"], secs=round(time.time() - t0, 2), Jcap=Jc)


def plant_noise():
    return {"noise_2m48": 16.0, "noise_off": 0.0}.get(MUT, 1.0)      # in units of 2^-52


def runner(mode, D, k):
    n, h = D - 2, H[D]
    if mode == "dd":
        return lambda p: evolve64(data_f64(n, nodes_of(D), h, p), p)
    if mode == "qd":
        return lambda p: evolve64(data_qd(n, nodes_of(D), h, p), p)
    if mode == "dq":
        return Quad(n, h, data_dq)
    if mode == "rq":
        return Quad(n, h, data_rq)
    if mode == "u64":
        return lambda p: evolve64(data_ulp(n, nodes_of(D), h, p, SEED), p)
    if mode == "u128":
        return Quad(n, h, lambda n_, N, h_, p: data_ulp(n_, N, h_, p, SEED))
    if mode == "v64":
        return lambda p: evolve64(data_ulp(n, nodes_of(D), h, p, SEED, data_f64), p)
    if mode == "v128":
        return Quad(n, h, lambda n_, N, h_, p: data_ulp(n_, N, h_, p, SEED, data_f64))
    if mode == "qq":
        return eb.Runner(n, h, "F")
    return eb.Runner(n, h, "F", noise=plant_noise(), seed=100000 * (k + 1))


def bisect_k(mode, D, k, out):
    """One bisection of bracket_k(k) with float64 midpoints to hi - lo <= TOL."""
    path = os.path.join(out, f"bisect_k{k}.json")
    if os.path.exists(path):
        return json.load(open(path))
    run = runner(mode, D, k)
    os.makedirs(out, exist_ok=True)
    sink = eb.LDSink(os.path.join(out, f"points_k{k}.jsonl"))
    count = [0]

    def counted(p):
        count[0] += 1
        return run(p)
    t0 = time.time()
    lo, hi = eb.bracket_k(k)
    lo, hi, stopped = threshold.bisect(counted, lo, hi, TOL, sink)
    rec = dict(mode=mode, D=D, h=H[D], k=k, lo=str(LD(lo)), hi=str(LD(hi)), pstar=str(LD(0.5) * (LD(lo) + LD(hi))), tol=TOL,
               stopped=stopped, runs=count[0], secs=round(time.time() - t0, 1), mutate=MUT, seed=SEED)
    json.dump(rec, open(path, "w"), indent=1)
    print(json.dumps(rec), flush=True)
    return rec


def cmd_bisect(a):
    os.makedirs(a.out, exist_ok=True)
    for k in range(a.k0, a.k1):
        bisect_k(a.mode, a.D, k, a.out)
    return 0


# --------------------------------------------------------------------------------------------------------------------
# records of #227
# --------------------------------------------------------------------------------------------------------------------
def pstar(path):
    b = json.load(open(path))
    return LD(0.5) * (LD(b["lo"]) + LD(b["hi"]))


def stored_F(raw227, D):
    return os.path.join(raw227, "runs", F_TAG[D], "bisect.json")


def stored_dd(raw227, D, k):
    return os.path.join(raw227, "runs", DD_TAG[D], f"f64_bisect_k{k}.json")


def same_ends(rec, stored):
    return float(LD(rec["lo"])) == stored["lo"] and float(LD(rec["hi"])) == stored["hi"]


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
RESULTS = []


def check(cid, text, ok, detail):
    RESULTS.append(dict(id=cid, text=text, ok=bool(ok), detail=detail))
    print(f"{'PASS' if ok else 'FAIL'} {cid:8s} {text}: {detail}", flush=True)


def differences(a, b, M):
    """(number of values that differ, largest relative difference) of two Data on their first M nodes."""
    num, big = 0, 0.0
    for x, y in ((a.Sp, b.Sp), (a.Sm, b.Sm)):
        x, y = x[:, :M].astype(LD), y[:, :M].astype(LD)
        ne = x != y
        num += int(ne.sum())
        if ne.any():
            big = max(big, float(np.max(np.abs(x[ne] - y[ne]) / np.maximum(np.abs(y[ne]), LD(1e-300)))))
    return num, big


def control_data(D, raw227):
    """D1: dq's data are dd's bit for bit. D2: qd's data are eb.rays_ld rounded once. At the stored float64 p*, two amplitudes apart."""
    n, h, N = D - 2, H[D], nodes_of(D)
    p0 = float(pstar(stored_F(raw227, D)))
    for tag, p in (("p*", p0), ("-0.01", -0.01 * (1 - 0.031))):
        dd = data_f64(n, N, h, p)
        for Nc in (N // 2 + 40, N + 400):              # the binary128 sweep's grids are shorter or longer than dd's
            M = min(N, Nc) + 1
            num, big = differences(data_dq(n, Nc, h, p), dd, M)
            check("D1", f"D={D} dq's data = dd's, p={tag}, N={Nc}", num == 0, f"{num} values differ, max rel {big:.2e}")
        ref = rounded(data_b128(n, N, h, p))
        qd = data_qd(n, N, h, p)
        num, big = differences(qd, ref, N + 1)
        ndd, bdd = differences(ref, dd, N + 1)
        check("D2", f"D={D} qd's data = rays_ld rounded once, p={tag}", num == 0 and qd.Sp.dtype == np.float64,
              f"{num} values differ, max rel {big:.2e}; from dd's data {ndd} of {6 * (N + 1)} differ, max rel {bdd:.2e}")


def control_dd(D, raw227, out):
    """Cd: this file's float64 engine on dd's data gives the stored float64 brackets."""
    for k in ((0, 1) if D == 4 else (0,)):
        rec = bisect_k("dd", D, k, os.path.join(out, f"dd_D{D}"))
        s = json.load(open(stored_dd(raw227, D, k)))
        check("Cd", f"D={D} k={k} float64 engine reproduces the record", same_ends(rec, s),
              f"lo {float(LD(rec['lo']))!r} hi {float(LD(rec['hi']))!r}, stored {s['lo']!r} {s['hi']!r}")


def control_qq(D, raw227, out):
    """Cq: the binary128 engine on qq's data gives the stored variant F."""
    ps = pstar(stored_F(raw227, D))
    if D == 4:
        for k in (0, 1):
            rec = bisect_k("qq", D, k, os.path.join(out, "qq_D4"))
            off = LD(rec["pstar"]) - ps
            check("Cq", f"D=4 k={k} binary128 engine against p*_F", abs(off) <= TOL, f"p* - p*_F = {float(off):+.2e}")
        return
    b = json.load(open(stored_F(raw227, D)))
    pts = [json.loads(s) for s in open(os.path.join(os.path.dirname(stored_F(raw227, D)), "points_bisect.jsonl"))]
    run = eb.Runner(D - 2, H[D], "F", tmax0=30.0)
    for end in ("lo", "hi"):
        want = [r for r in pts if LD(r["A"]) == LD(b[end])][-1]
        got = run(LD(b[end]))
        check("Cq", f"D={D} fate and T at the stored {end} of variant F", got["fate"] == want["fate"] and got["T"] == want["T"],
              f"fate {got['fate']} T {got['T']}, stored {want['fate']} {want['T']}")


def cmd_controls(a):
    os.makedirs(a.out, exist_ok=True)
    for part in a.parts.split(","):
        RESULTS.clear()
        {"data": lambda: control_data(a.D, a.raw227), "dd": lambda: control_dd(a.D, a.raw227, a.out),
         "qq": lambda: control_qq(a.D, a.raw227, a.out)}[part]()
        tag = f"_{MUT}" if MUT else ""
        json.dump(RESULTS, open(os.path.join(a.out, f"controls_D{a.D}_{part}{tag}.json"), "w"), indent=1)
        if not all(r["ok"] for r in RESULTS):
            return 1
    return 0


# --------------------------------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------------------------------
def offsets(folder, ref, K_):
    """p*_k - ref for the bisections of a folder, k = 0 .. K_-1, or None if one is missing."""
    paths = [os.path.join(folder, f"bisect_k{k}.json") for k in range(K_)]
    if not all(os.path.exists(p) for p in paths):
        return None
    return np.array([LD(json.load(open(p))["pstar"]) - ref for p in paths], LD)


def stats(v):
    v = np.asarray(v, float)
    sd = v.std(ddof=1) if len(v) > 1 else 0.0
    return f"mean {v.mean():+.4e}  rms {math.sqrt((v ** 2).mean()):.4e}  sd {sd:.3e}  median {np.median(v):+.4e}  (n = {len(v)})"


def split(raw227, raw, D, quiet=False):
    """The measured offset m and its two parts d, e at D, or None if the runs are not complete."""
    ps = pstar(stored_F(raw227, D))
    m = np.array([pstar(stored_dd(raw227, D, k)) - ps for k in range(K[D])], LD)
    d = offsets(os.path.join(raw, "runs", f"dq_D{D}"), ps, K[D])
    e = offsets(os.path.join(raw, "runs", f"qd_D{D}"), ps, K[D])
    if d is None or e is None:
        return None
    if not quiet:
        print(f"\nD = {D}, h = {H[D]}, p*_F = {ps}")
        print("   k      m (float64 run)      d (data)     e (evolution)     d + e - m")
        for k in range(K[D]):
            print(f"  {k:2d}  {float(m[k]):+16.4e}  {float(d[k]):+14.4e}  {float(e[k]):+14.4e}  {float(d[k] + e[k] - m[k]):+14.4e}")
        for name, v in (("m", m), ("d", d), ("e", e), ("d+e-m", d + e - m)):
            print(f"  {name:6s} {stats(v)}")
        r = np.asarray(d + e - m, float)
        print(f"  standard error of the paired residual {r.std(ddof=1) / math.sqrt(len(r)):.2e}")
    return d, e, m


def acceptance(D, parts, label):
    d, e, m = parts
    dm = LD(0) if MUT == "drop_data" else np.mean(d)
    em = -np.mean(e) if MUT == "evol_sign" else np.mean(e)
    mm = np.mean(m)
    ratio = float(abs(dm + em - mm) / abs(mm))
    check("A", f"D={D} {label}|mean d + mean e - mean m| <= 0.3 |mean m|", ratio <= 0.3,
          f"d {float(dm):+.3e} + e {float(em):+.3e} against m {float(mm):+.3e}: ratio {ratio:.3f}")
    return ratio


def planted():
    """Ca: known parts written as records and read by the same loader and check."""
    ps = LD("4.752772534110645445828492453959e-05")
    for label, factor, want in (("planted m = d + e: ", 1, True), ("planted m = 2 (d + e): ", 2, False)):
        with tempfile.TemporaryDirectory() as tmp:
            r227, raw = os.path.join(tmp, "r227"), os.path.join(tmp, "raw")
            for path, val in [(stored_F(r227, 4), ps)] + [(stored_dd(r227, 4, k), ps + factor * LD("1.8e-14")) for k in range(K[4])]:
                os.makedirs(os.path.dirname(path), exist_ok=True)
                json.dump(dict(lo=str(val), hi=str(val)), open(path, "w"))
            for mode, off in (("dq", LD("1.0e-14")), ("qd", LD("0.8e-14"))):
                os.makedirs(os.path.join(raw, "runs", f"{mode}_D4"))
                for k in range(K[4]):
                    json.dump(dict(pstar=str(ps + off)), open(os.path.join(raw, "runs", f"{mode}_D4", f"bisect_k{k}.json"), "w"))
            before = len(RESULTS)
            ratio = acceptance(4, split(r227, raw, 4, quiet=True), label)
            got = RESULTS[before]["ok"]
            del RESULTS[before:]
            check("Ca", f"{label}A must {'pass' if want else 'fail'}", got == want, f"ratio {ratio:.3f}")


def p1(raw227, folder, count):
    v = offsets(folder, pstar(stored_F(raw227, 4)), count)
    if v is None:
        print(f"P1 not run: {folder} is incomplete")
        return
    rms = math.sqrt(float(np.mean(v ** 2)))
    print(f"  plant {stats(v)}")
    check("P1", f"planted noise rms within a factor 3 of {P1_RMS:g} (K = {count})", P1_RMS / 3 <= rms <= 3 * P1_RMS,
          f"rms {rms:.3e} in [{P1_RMS / 3:.2e}, {3 * P1_RMS:.2e}]")


def ulp_reading(raw227, raw, x="u"):
    """Per seed the shifts p*_x64,k - p*_x128, or None if a run is missing."""
    ps = pstar(stored_F(raw227, 4))
    rows = []
    for s in SEEDS:
        v = offsets(os.path.join(raw, "runs", f"{x}64_s{s}"), ps, 8)
        w = offsets(os.path.join(raw, "runs", f"{x}128_s{s}"), ps, 1)
        if v is None or w is None:
            return None
        rows.append((np.asarray(v - w[0], float), float(w[0])))
    se = math.sqrt(float(np.mean([x.var(ddof=1) for x, _ in rows])) / 8)
    u = [float(x.mean()) for x, _ in rows]
    return rows, u, se, max(u) - min(u)


def ulp_planted():
    """U2: known shifts written as records and read by the same function."""
    ps = LD("4.752772534110645445828492453959e-05")
    scatter = [LD(x) * LD("1e-15") for x in (-7, -5, -3, -1, 1, 3, 5, 7)]
    for label, raised, want in (("four equal shifts", LD(0), False), ("one shift raised by 2e-14", LD("2e-14"), True)):
        with tempfile.TemporaryDirectory() as tmp:
            r227, raw = os.path.join(tmp, "r227"), os.path.join(tmp, "raw")
            os.makedirs(os.path.dirname(stored_F(r227, 4)))
            json.dump(dict(lo=str(ps), hi=str(ps)), open(stored_F(r227, 4), "w"))
            for s in SEEDS:
                for mode, count, off in (("u64", 8, raised if s == 3 else LD(0)), ("u128", 1, LD(0))):
                    os.makedirs(os.path.join(raw, "runs", f"{mode}_s{s}"))
                    for k in range(count):
                        val = ps + off + (scatter[k] if mode == "u64" else LD(0))
                        json.dump(dict(pstar=str(val)), open(os.path.join(raw, "runs", f"{mode}_s{s}", f"bisect_k{k}.json"), "w"))
            _, _, se, spread = ulp_reading(r227, raw)
            check("U2", f"planted {label}: reading must be {'yes' if want else 'no'}", (spread > 4 * se) == want,
                  f"spread {spread:.2e} against 4 se = {4 * se:.2e}")


def bias_shown(v, u):
    return min(v) > max(u)


def v_planted():
    """U3."""
    u = [-4e-16, 2.8e-15, 6.0e-15, -9.0e-15, 9.2e-15]
    for label, v, want in (("v = u + 2.5e-14", [x + 2.5e-14 for x in u[1:]], True), ("v = u's own values", u[1:], False)):
        check("U3", f"planted {label}: reading must be {'yes' if want else 'no'}", bias_shown(v, u) == want,
              f"min v {min(v):+.2e}, max u {max(u):+.2e}")


def ulp_data_controls(raw227):
    """U0 and U1 at the stored float64 p*."""
    n, h, N = 2, H[4], nodes_of(4)
    p = float(pstar(stored_F(raw227, 4)))
    qd = data_qd(n, N, h, p)
    num, big = differences(data_ulp(n, N, h, p, 0), qd, N + 1)
    check("U0", "seed 0 data = qd's data", num == 0, f"{num} values differ, max rel {big:.2e}")
    for base, s in [(b, s) for b in (data_rq, data_f64) for s in SEEDS]:
        ref = base(n, N, h, p)
        d = data_ulp(n, N, h, p, s, base)
        wrong = 0
        for x, y in ((d.Sp, ref.Sp), (d.Sm, ref.Sm)):
            x, y = x[:, 1:], y[:, 1:]
            wrong += int(np.sum((y != 0) & (x != np.nextafter(y, np.inf)) & (x != np.nextafter(y, -np.inf))))
            wrong += int(np.sum((y == 0) & (x != 0))) + int(np.sum(x[1] != y[1]))
        unmirrored = int(np.sum(d.Sm[0] != d.Sp[0])) + int(np.sum(d.Sm[2] != -d.Sp[2]))
        num, _ = differences(d, ref, N + 1)
        check("U1", f"{'qd' if base is data_rq else 'dd'} data, seed {s}: one ulp per value and mirrored", wrong == 0 and unmirrored == 0,
              f"{num} of {6 * (N + 1)} values moved, {wrong} not by one ulp, {unmirrored} of {2 * (N + 1)} mirror pairs broken")


def cmd_ulp(a):
    ulp_data_controls(a.raw227)
    ulp_planted()
    v_planted()
    got = ulp_reading(a.raw227, a.raw)
    if got is None:
        print("diagnostic U runs are not complete")
    else:
        rows, u, se, spread = got
        for s, (x, w), us in zip(SEEDS, rows, u):
            print(f"  seed {s}: p*_u128 - p*_F = {w:+.3e}   u_s = {us:+.4e}   sd of p*_u64 {x.std(ddof=1):.2e}")
        print(f"  se = {se:.2e}, max u - min u = {spread:.3e}, 4 se = {4 * se:.3e}")
        print(f"  reading: the float64 shift {'depends' if spread > 4 * se else 'is not shown to depend'} on the data's bits")
        print(f"  second prediction |p*_u128 - p*_F| <= 1e-14: {'held' if all(abs(w) <= 1e-14 for _, w in rows) else 'did not hold'}")
        ps = pstar(stored_F(a.raw227, 4))
        qd = offsets(os.path.join(a.raw, "runs", "qd_D4"), ps, 8)
        rq = offsets(os.path.join(a.raw, "runs", "rq_D4"), ps, 1)
        dq = offsets(os.path.join(a.raw, "runs", "dq_D4"), ps, 1)
        got_v = ulp_reading(a.raw227, a.raw, "v")
        if got_v is None:
            print("diagnostic V runs are not complete")
        else:
            u0 = float(np.mean(qd) - rq[0])
            m8 = np.array([pstar(stored_dd(a.raw227, 4, k)) - ps for k in range(8)], LD)
            vrows, v, vse, _ = got_v
            for s, (x, w), vs in zip(SEEDS, vrows, v):
                print(f"  seed {s}: p*_v128 - p*_F = {w:+.3e}   v_s = {vs:+.4e}   sd of p*_v64 {x.std(ddof=1):.2e}")
            print(f"  u_0 = {u0:+.4e} (rounded data, unperturbed); dd unperturbed, k = 0..7: m - d = {float(np.mean(m8) - dq[0]):+.4e}")
            print(f"  min v = {min(v):+.3e}, max u_0..u_4 = {max([u0] + u):+.3e}")
            print(f"  reading: a bias of float64-built data is {'shown' if bias_shown(v, [u0] + u) else 'not shown'}")
    bad = [r for r in RESULTS if not r["ok"]]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass")
    return 1 if bad else 0


def cmd_analyze(a):
    runs = os.path.join(a.raw, "runs")
    ps4 = pstar(stored_F(a.raw227, 4))
    if MUT in ("noise_2m48", "noise_off"):
        p1(a.raw227, os.path.join(runs, f"mut_{MUT}"), 4 if MUT == "noise_2m48" else 2)
    elif MUT == "data_b128":
        v = offsets(os.path.join(runs, "mut_data_b128"), ps4, 1)
        check("E", "declared effect of data_b128: |d_0| <= 1e-16", v is not None and abs(v[0]) <= TOL, f"d_0 = {float(v[0]):+.2e}")
    elif MUT == "data_f64":
        for k in (0, 1):
            rec = json.load(open(os.path.join(runs, "mut_data_f64", f"bisect_k{k}.json")))
            check("E", f"declared effect of data_f64: qd k={k} = the stored float64 bracket", same_ends(rec, json.load(open(stored_dd(a.raw227, 4, k)))),
                  f"p* - p*_F = {float(LD(rec['pstar']) - ps4):+.4e}")
    elif MUT in ("drop_data", "evol_sign"):
        planted()
        for D in (4, 5, 6):
            parts = split(a.raw227, a.raw, D, quiet=True)
            if parts is not None:
                acceptance(D, parts, "real data: ")
    else:
        got, want = json.load(open(os.path.join(runs, "R", "bisect.json"))), json.load(open(stored_F(a.raw227, 4)))
        check("R", "extended_bisect.py reproduces the stored binary128 bracket at D = 4",
              got["lo"] == want["lo"] and got["hi"] == want["hi"], f"lo {got['lo']} hi {got['hi']}, {got['runs']} runs")
        planted()
        for path in sorted(glob.glob(os.path.join(runs, "controls", "controls_D*.json"))):
            if not any(path.endswith(f"_{m}.json") for m in MUTATIONS):
                for r in json.load(open(path)):
                    check(r["id"], r["text"], r["ok"], r["detail"])
        p1(a.raw227, os.path.join(runs, "plant_D4"), K[4])
        for D in (4, 5, 6):
            parts = split(a.raw227, a.raw, D)
            if parts is None:
                print(f"\nD = {D}: not run or incomplete")
                continue
            acceptance(D, parts, "")
            rq = offsets(os.path.join(runs, f"rq_D{D}"), pstar(stored_F(a.raw227, D)), 8)
            if rq is not None:
                print(f"  rq (data rounded once, binary128 evolution), diagnostic: {stats(rq)}")
                print("  rq per k: " + " ".join(f"{float(x):+.2e}" for x in rq))
    bad = [r for r in RESULTS if not r["ok"]]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass")
    return 1 if bad else 0


def main():
    global MUT, SEED
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("bisect", "controls", "planted", "analyze", "ulp"))
    ap.add_argument("--mode", choices=("qq", "dd", "dq", "qd", "rq", "plant", "u64", "u128", "v64", "v128"))
    ap.add_argument("--D", type=int, default=4)
    ap.add_argument("--k0", type=int, default=0)
    ap.add_argument("--k1", type=int, default=1)
    ap.add_argument("--out")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--parts", default="data")
    ap.add_argument("--raw227", default="../../../negative-mass-raw/I227-rpi5")
    ap.add_argument("--raw", default="../../../negative-mass-raw/I330-rpi5")
    ap.add_argument("--mutate", choices=MUTATIONS)
    a = ap.parse_args()
    MUT, SEED = a.mutate, a.seed
    eb.cp.need_binary128(LD)
    if a.cmd == "planted":
        planted()
        return 0 if all(r["ok"] for r in RESULTS) else 1
    return {"bisect": cmd_bisect, "controls": cmd_controls, "analyze": cmd_analyze, "ulp": cmd_ulp}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
