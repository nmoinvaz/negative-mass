#!/usr/bin/env python3
"""#205: where the conical flow stops following N4's solutions.

  python conical_cstar.py step1 [--out=FILE] [--raw=DIR] [--mutate=NAME]

step1 asks whether #183's c* depends on the floor eta = 1e-6. It walks `offgrid walk --to FLOOR --rstop R` (the crate's
floor is a constant, so the walk subcommand carries the floor) and labels each walk

  S       the locator fires with |F/F'| <= 10 R: an F->0 end at eta* >= FLOOR (eta* = x - alpha F/F', alpha = 2/(x^2+4))
  FLOOR   the walk reaches FLOOR
  INNER   the locator fires with |F/F'| > 10 R: a near-singular crossing with F finite; the walk is repeated with R/100
          down to RMIN
  OTHER   any other stop

The controls run first and the script exits 1 when one fails. Each can be broken on purpose with --mutate=NAME:
  eq-coeff, locator-side   the crate's own mutations, passed to every offgrid call
  eta-scale                the eta* estimate is multiplied by 1.001
  swap                     the bisection takes FLOOR for S

Decision rule (fixed before the run), with C*(f) the transition at floor f and R = C*(1e-10)/C*(1e-6):
  (a) c* is a property of the flow: R - 1 <= 1e-3 at both F_inf
  (b) C* moves with the floor: C* strictly increases as f falls, R - 1 >= 0.1 at both F_inf, and eta* falls monotonically
      with C in the table
  (c) neither
"""
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "conical_global", "target", "release", "offgrid")
CRATE_MUT = ("eq-coeff", "locator-side", "series-coeff", "recip-dd", "start-bar", "n-drift")
RMIN = 1e-18

OPTS = {}
for a in sys.argv[2:]:
    k, _, v = a.lstrip("-").partition("=")
    OPTS[k] = v
MUT = OPTS.get("mutate")
RAW = os.path.expanduser(OPTS.get("raw", "~/Source/negative-mass-raw/I205-rpi5"))
OUT = OPTS.get("out")
LOG = None
NCALLS = 0
T0 = time.time()
LINES = []


def end_text(v):
    if v["label"] == "S":
        return f"S {v['eta']:.6e}"
    if v["label"] == "INNER":
        return f"INNER x {v['x']:.4e} F/p {v['F'] / v['p']:.3f}"
    return v["label"]


def say(s=""):
    print(s, flush=True)
    LINES.append(s)


def crate(cmd, extra):
    global NCALLS
    args = [BIN, cmd, "--prec", "dd", "--mode", "conserve"] + [str(e) for e in extra]
    if MUT in CRATE_MUT:
        args.append(f"--mutate={MUT}")
    env = dict(os.environ, OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    r = subprocess.run(args, capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise RuntimeError(f"offgrid {' '.join(args[1:])[:300]}: exit {r.returncode}: {r.stderr[-300:]}")
    out = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
    NCALLS += 1
    if LOG:
        LOG.write(json.dumps({"args": args[1:], "out": out}) + "\n")
        LOG.flush()
    return out


def alpha(x):
    return 2.0 / (x * x + 4.0)


def rstop_for(floor):
    return min(1e-12, max(1e-4 * floor, RMIN))


def classify(fi, C, floor, rs=None):
    rs = rstop_for(floor) if rs is None else rs
    while True:
        j = crate("walk", ["--fi", repr(fi), "--c", repr(C), "--to", repr(floor), "--rstop", repr(rs), "--rabs", "1"])[0]
        if "stop" not in j:
            return dict(label="NOSTART", eta=None, rs=rs)
        stop, x, F, F1 = j["stop"], j["x"], j["F"][0], j["F1"][0]
        if stop == "End":
            return dict(label="FLOOR", eta=None, x=x, F=F, p=x * F1, rs=rs)
        if stop == "Singular":
            if abs(F / F1) <= min(10 * rs, 1e-3 * x):
                return dict(label="S", eta=(x - alpha(x) * F / F1) * (1.001 if MUT == "eta-scale" else 1.0), x=x, F=F, p=x * F1, rs=rs)
            if rs / 100 >= RMIN * 0.999:
                rs /= 100
                continue
            return dict(label="INNER", eta=None, x=x, F=F, p=x * F1, rs=rs)
        return dict(label="OTHER:" + stop, eta=None, x=x, F=F, p=x * F1, rs=rs)


def is_s(v):
    if v["label"] not in ("S", "FLOOR"):
        raise RuntimeError(f"label {v['label']} at x = {v.get('x')}")
    return (v["label"] != "S") if MUT == "swap" else (v["label"] == "S")


def is_stop(fi, C, floor):
    j = crate("walk", ["--fi", repr(fi), "--c", repr(C), "--to", repr(floor), "--rstop", repr(rstop_for(floor)), "--rabs", "1"])[0]
    if "stop" not in j or j["stop"] not in ("End", "Singular"):
        raise RuntimeError(f"C = {C!r} at floor {floor:g}: {j.get('stop', 'NOSTART')}")
    return (j["stop"] == "End") if MUT == "swap" else (j["stop"] == "Singular")


def bisect_floor(fi, floor, c_lo, rel=1e-12):
    lo, hi = c_lo, c_lo * 1.1
    if not is_stop(fi, lo, floor):
        raise RuntimeError(f"start C={lo} at floor {floor:g} does not stop above the floor")
    n = 0
    while is_stop(fi, hi, floor):
        lo, hi = hi, hi * 1.15
        n += 1
        if n > 80:
            raise RuntimeError("no S->FLOOR change found")
    while hi - lo > rel * (1 + max(abs(lo), abs(hi))):
        mid = 0.5 * (lo + hi)
        if is_stop(fi, mid, floor):
            lo = mid
        else:
            hi = mid
    return lo, hi, classify(fi, lo, floor), classify(fi, hi, floor)


def h_root(K):
    h = lambda e: K + 7 / 8 * math.asinh(e) + e * math.sqrt(e * e + 1) / 8
    lo, hi = 0.0, 50.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if h(m) < 0 else (lo, m)
    return 0.5 * (lo + hi)


def k_of_c(c):
    return (c - 7 * math.log(2) - 19 / 4) / 8


C183 = {0.01: (0.4922912683132, 9.1e-13, (0.0, 1.0)), 0.1: (6.15078139003, 6.8e-12, (5.62341, 7.49894))}
FLOORS = (1e-6, 1e-8, 1e-10, 1e-12, 1e-14)
START = {0.01: 0.40, 0.1: 5.0}
GRID = {
    0.01: [0.30, 0.40, 0.45, 0.48, 0.49, 0.4922912683132381, 0.50, 0.52, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20],
    0.1: [3, 4, 5, 6, 6.15078139003, 6.5, 7, 8, 9, 9.3, 10, 11, 12, 13, 14],
}
SMALLK = {0.01: [-0.50, -0.30, -0.25, -0.20, -0.17, -0.15, -0.10, 0.0, 0.3], 0.005: [-0.50, -0.30, -0.25, -0.20, -0.17, -0.15, -0.10, 0.0, 0.3]}


def controls():
    ok = True

    def chk(name, passed, msg):
        nonlocal ok
        ok &= passed
        say(f"[{'PASS' if passed else 'FAIL'}] {name}: {msg}")

    say("controls")
    res, parts = {}, []
    for fi, (c183, w183, (a, b)) in C183.items():
        r = crate("bisect", ["--fi", repr(fi), "--c", f"{a!r},{b!r}"])[0]
        res[fi] = r["lo"]
        parts.append(f"F_inf={fi:g}: crate bisect {r['lo']:.13g} ({r['iters']} iterations, width {r['hi'] - r['lo']:.1e}) vs #183 {c183:.13g} (width {w183:.1e}), "
                     f"difference {r['lo'] - c183:+.1e}")
    chk("K1 reproduction", all(abs(res[fi] - C183[fi][0]) <= C183[fi][1] for fi in C183), "; ".join(parts))
    parts, good = [], True
    for fi, (c183, w183, _) in C183.items():
        try:
            lo, hi, vlo, vhi = bisect_floor(fi, 1e-6, START[fi])
        except RuntimeError as e:
            good = False
            parts.append(f"F_inf={fi:g}: {e}")
            continue
        d = lo - c183
        good &= abs(d) <= w183 + 1e-12 * (1 + c183) and vlo["label"] == "S" and vhi["label"] == "FLOOR"
        parts.append(f"F_inf={fi:g}: walk bisection at floor 1e-6, R 1e-12: C* = {lo:.13g}, difference {d:+.1e}, ends {vlo['label']}|{vhi['label']}")
    say(f"[NOTE] K1b (rule written before the run: walk-route C* within #183's bracket width plus 1e-12(1+C)): {'met' if good else 'NOT MET'}: " + "; ".join(parts))
    parts, good = [], True
    for fi, (c183, w183, _) in C183.items():
        try:
            cs_ = []
            for rs in (1e-11, 1e-12, 1e-13, 1e-14, 1e-15):
                lo = START[fi]
                hi = lo * 1.1
                while is_s(classify(fi, hi, 1e-6, rs=rs)):
                    lo, hi = hi, hi * 1.15
                while hi - lo > 1e-13 * (1 + hi):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if is_s(classify(fi, mid, 1e-6, rs=rs)) else (lo, mid)
                cs_.append(lo)
        except RuntimeError as e:
            good = False
            parts.append(f"F_inf={fi:g}: {e}")
            continue
        spread = max(cs_) - min(cs_)
        d = cs_[1] - c183
        good &= abs(d) <= spread
        parts.append(f"F_inf={fi:g}: C* at R = 1e-11 ... 1e-15: {', '.join(f'{x:.11f}' for x in cs_)}; spread {spread:.1e}; R = 1e-12 minus #183 {d:+.1e}")
    chk("K1c walk route to its own resolution", good, "walk-route C* at floor 1e-6 within its spread over R of #183's C*: " + "; ".join(parts))
    K = -0.5
    c = 8 * K + 7 * math.log(2) + 19 / 4
    e0, rows, rel = h_root(K), [], []
    for fi in (0.02, 0.01, 0.005):
        v = classify(fi, c * fi, 1e-6)
        rel.append(abs(v["eta"] - e0) / e0 if v["label"] == "S" else float("nan"))
        rows.append(f"{fi:g}: {v['eta']:.8f} ({rel[-1]:.2e})" if v["label"] == "S" else f"{fi:g}: {v['label']}")
    ratios = [rel[0] / rel[1], rel[1] / rel[2]]
    chk("K2 planted closed form", rel[2] <= 1e-4 and all(3 <= q <= 5 for q in ratios),
        f"K = {K}, root of h = {e0:.8f}; eta* (relative difference) at F_inf {', '.join(rows)}; ratios per halving {ratios[0]:.2f}, {ratios[1]:.2f}")
    fi, C = 0.01, 0.30
    vs = [classify(fi, C, f) for f in FLOORS[:4]]
    spread = max(abs(v["eta"] - vs[0]["eta"]) / vs[0]["eta"] for v in vs if v["eta"] is not None) if all(v["label"] == "S" for v in vs) else float("nan")
    chk("K3 floor invariance", all(v["label"] == "S" for v in vs) and spread <= 1e-7,
        f"F_inf = {fi}, C = {C}: labels {[v['label'] for v in vs]}, eta* {[f'{v['eta']:.10g}' if v['eta'] else None for v in vs]}, spread {spread:.1e}")
    return ok


def step1():
    if not controls():
        say("A control failed: stopping before the tables.")
        return 1
    say()
    say("C*(floor): the transition between a Singular stop above the floor and an End at the floor, relative width 1e-12")
    say(f"  {'F_inf':>6} {'floor':>7} {'R':>7} {'C*':>16} {'c*':>10} {'stop end':>34} {'FLOOR end p0':>13} {'dc*/dln(1/floor)':>17}")
    cs = {}
    for fi in (0.01, 0.1):
        prev = None
        for f in FLOORS:
            lo, hi, vlo, vhi = bisect_floor(fi, f, START[fi] if prev is None else prev)
            slope = "" if prev is None else f"{(lo / fi - cs[(fi, last)] / fi) / math.log(last / f):17.4f}"
            say(f"  {fi:6g} {f:7.0e} {rstop_for(f):7.0e} {lo:16.10f} {lo / fi:10.4f} {end_text(vlo):>34} {vhi['p']:13.5e} {slope}")
            cs[(fi, f)] = lo
            prev, last = lo, f
    say()
    say("eta*(c) at the walk's own F->0 end (floor 1e-14; rows below the transition at 1e-6 are above it in eta*)")
    say(f"  {'F_inf':>6} {'C':>16} {'c':>9} {'label':>6} {'R':>7} {'eta*':>13} {'ln eta*':>9} {'dln eta*/dC':>12}")
    mono = True
    for fi, cl in ((0.01, GRID[0.01]), (0.1, GRID[0.1])):
        prev = None
        for C in cl:
            v = classify(fi, C, 1e-14, rs=1e-12)
            if v["label"] == "S":
                le = math.log(v["eta"])
                sl = "" if prev is None else f"{(le - prev[1]) / (C - prev[0]):12.3f}"
                mono &= prev is None or le < prev[1]
                prev = (C, le)
                say(f"  {fi:6g} {C:16.12g} {C / fi:9.3f} {v['label']:>6} {v['rs']:7.0e} {v['eta']:13.6e} {le:9.4f} {sl}")
            else:
                say(f"  {fi:6g} {C:16.12g} {C / fi:9.3f} {v['label']:>6} {v['rs']:7.0e} {end_text(v)}")
    say()
    say("small K (c = 8K + 7 ln 2 + 19/4), eta* against the root of h; F_inf -> 0 limit of the flow is the root only while the two agree")
    say(f"  {'K':>6} {'c':>8} {'root of h':>10} " + " ".join(f"eta* at F_inf={f:<6g}" for f in (0.01, 0.005)))
    for K in SMALLK[0.01]:
        c = 8 * K + 7 * math.log(2) + 19 / 4
        cells = []
        for fi in (0.01, 0.005):
            v = classify(fi, c * fi, 1e-14, rs=1e-12)
            cells.append(f"{v['eta']:.8f}" if v["label"] == "S" else v["label"])
        r = f"{h_root(K):10.6f}" if K < 0 else f"{'none':>10}"
        say(f"  {K:6.2f} {c:8.4f} {r} " + " ".join(f"{x:>20}" for x in cells))
    say()
    inc = {fi: all(cs[(fi, a)] < cs[(fi, b)] for a, b in zip(FLOORS, FLOORS[1:])) for fi in (0.01, 0.1)}
    R = {fi: cs[(fi, 1e-10)] / cs[(fi, 1e-6)] for fi in (0.01, 0.1)}
    a_ = all(R[fi] - 1 <= 1e-3 for fi in R)
    b_ = all(inc.values()) and all(R[fi] - 1 >= 0.1 for fi in R) and mono
    say(f"R = C*(1e-10)/C*(1e-6): {R[0.01]:.4f} (F_inf 0.01), {R[0.1]:.4f} (F_inf 0.1); C* increasing with falling floor: {inc}; eta* monotone in the table: {mono}")
    say(f"DECISION: {'(a) c* is a property of the flow' if a_ else '(b) C* moves with the floor' if b_ else '(c) neither'}")
    say(f"{NCALLS} offgrid calls, {time.time() - T0:.0f} s")
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] != "step1":
        sys.exit(__doc__)
    if MUT and MUT not in CRATE_MUT + ("eta-scale", "swap"):
        sys.exit(f"unknown mutation {MUT}")
    os.makedirs(RAW, exist_ok=True)
    LOG = open(os.path.join(RAW, "step1_walks.jsonl" if not MUT else f"step1_walks_mut_{MUT}.jsonl"), "w")
    rc = step1()
    if OUT:
        with open(OUT, "w") as fh:
            fh.write("\n".join(LINES) + "\n")
    sys.exit(rc)
