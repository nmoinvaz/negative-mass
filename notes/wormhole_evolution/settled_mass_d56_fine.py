#!/usr/bin/env python3
"""#246's settled_mass_d56.py at half its finest h (#300): bisect p*_h there (k = 3), then #246's chain job unchanged.

    python3 settled_mass_d56_fine.py pstar --n=3 --fam=S --out=RAW/runs --from=RAW246/runs
    python3 settled_mass_d56_fine.py job   --n=3 --fam=S --k=3 --delta=1e-8 --out=RAW/runs/<tag> --pstar=RAW/runs [--noise=U --seed=S]
    python3 settled_mass_d56_fine.py lanes --raw=RAW --from=RAW246/runs --jobs=FILE --lane=L --nlanes=N [--dry]
    python3 settled_mass_d56_fine.py analyze --raw=RAW --from=RAW246 [--n=3] [--mutate=NAME]

`pstar` bisects p*_h at h = h(k=2)/2 to hi - lo <= 1e-14 with #40's bisection (threshold.bisect on threshold.point, #40's X), inside
p*(k=2) -/+ 4 |p*(k=1) - p*(k=2)| read from #246's raw, and writes pstar_D<D>_<fam>_k3.json in #246's format, so #246's `job` reads it
unchanged. `lanes` runs groups "N FAM" of FILE, one per lane: the bisection, then the job at delta = 1e-8 without noise and with #246's
ulp-noise realizations (u, seed) = (1, 1), (1, 2), (1, 3), (64, 1), (2^20, 1), into #246's layout RAW/runs/D<D>_<fam>_k3_d1e-8[_rn_u<u>_s<s>].
A stage whose last rc is 0 is skipped; a log is never overwritten (#285's `settled_mass_rn_jobs.run`). On Windows `resource` comes from
the peak working set (#286's `settled_mass_b_x40.win_resource`).
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
NOISE = ((1.0, 1), (1.0, 2), (1.0, 3), (64.0, 1), (1048576.0, 1))      # #246's (u, seed), the 2^20 dose written in full


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def pstar(o):
    sys_argv, sys.argv = sys.argv, sys.argv[:1]
    import settled_mass_d56 as d
    import threshold as th
    sys.argv = sys_argv
    n, fam = int(o["n"]), o["fam"]
    D = n + 2
    p = [json.load(open(os.path.join(o["from"], f"pstar_D{D}_{fam}_k{k}.json"))) for k in (1, 2)]
    h3 = p[1]["h"] / 2.0
    w = 4.0 * abs(p[0]["ps"] - p[1]["ps"])
    lo, hi = p[1]["ps"] - w, p[1]["ps"] + w
    X = th.CRIT["X"][fam][n]
    os.makedirs(o["out"], exist_ok=True)
    sink = th.Sink(os.path.join(o["out"], f"points_D{D}_{fam}_k3.jsonl"))
    t0 = time.time()
    lo, hi, stopped = th.bisect(lambda a: th.point(n, fam, h3, X, a), lo, hi, 1e-14, sink)
    res = dict(n=n, D=D, fam=fam, k=3, h=h3, h_job_log=repr(h3), lo=lo, hi=hi, ps=0.5 * (lo + hi), stopped=stopped, X=X,
               source=f"bisected here (#300) inside p*(k=2) -/+ {w:.3e}", secs=round(time.time() - t0, 1))
    json.dump(res, open(os.path.join(o["out"], f"pstar_D{D}_{fam}_k3.json"), "w"), indent=1)
    print(json.dumps(res), flush=True)


def lanes(o):
    import settled_mass_rn_jobs as rj
    root, lane, nl, dry = o["raw"], int(o["lane"]), int(o["nlanes"]), "dry" in o
    runs = os.path.join(root, "runs")
    groups = [ln.split() for ln in open(o["jobs"]) if ln.strip() and not ln.startswith("#")]
    me = os.path.abspath(__file__)
    for i, (N, FAM) in enumerate(groups):
        if i % nl != lane:
            continue
        D = int(N) + 2
        logs = os.path.join(runs, "logs", f"D{D}_{FAM}_k3")
        stages = [("pstar", [me, "pstar", f"--n={N}", f"--fam={FAM}", f"--out={runs}", f"--from={o['from']}"])]
        for u, s in ((0.0, 0),) + NOISE:
            tag = f"D{D}_{FAM}_k3_d1e-8" + ("" if u == 0.0 else f"_rn_u{u:g}_s{s}")          # #246's run names (2^20 is u1.04858e+06 there)
            extra = [] if u == 0.0 else [f"--noise={u!r}", f"--seed={s}"]
            stages.append((tag, [me, "job", f"--n={N}", f"--fam={FAM}", "--k=3", "--delta=1e-8", f"--out={os.path.join(runs, tag)}", f"--pstar={runs}"] + extra))
        for stem, argv in stages:
            if rj.rc_ok(logs, stem):
                continue
            t0 = time.time()
            rc = rj.run([sys.executable] + argv, logs, stem, dry)
            print(f"{time.strftime('%F %T')} lane {lane}: D{D} {FAM} {stem} rc={rc} {time.time() - t0:.0f} s", flush=True)
            if rc != 0:
                break
    print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)


def analyze(o):
    """#300's analysis, declared in I300-win's README before the runs. Per family at D = n + 2:
    RUNS  every k = 3 bisection hi - lo <= 1e-14 with no stop; every k = 3 chain at its limit.
    R     #246's rule at k = 3: per window of x+ - x+_f (smg.WINDOWS), the scatter max |M_noisy - M| over the u = 1, 64 realizations
          against the noise-free run, over E = max |M(k=2) - M(k=3)| (sm.band_orders, the same windows); R = max over the windows;
          R >= 1 "reached", 0.1 to 1 "approached", < 0.1 "not reached". Reported, not gated (the issue asks for R >= 1).
    RNR   the 2^20 dose moves M by at least 10 times the 2^-52 scatter in every window (gated, as #246).
    Order the plateau (mean of M over the last 1.0 of x+) at k = 1, 2, 3 and its observed order, reported.
    Mutations: e_coarse (E from k = 1 against 2 in place of 2 against 3: R falls), rnr_swap (the 2^20 run replaced by (1, 1): RNR fails)."""
    import numpy as np
    sys_argv, sys.argv = sys.argv, sys.argv[:1]
    import settled_mass as sm
    import settled_mass_g as smg
    sys.argv = sys_argv
    raw, r246, mut = o["raw"], o["from"], o.get("mutate")
    n = int(o.get("n", 3))
    D = n + 2
    W = smg.WINDOWS
    bad = []

    def load(root, tag):
        p = os.path.join(root, "runs", tag)
        return dict(np.load(os.path.join(p, "series.npz"))), json.load(open(os.path.join(p, "summary.json")))

    print(f"settled_mass_d56_fine.py analyze: D = {D}, raw {raw}, #246 {r246}, numpy {np.__version__}, mutation {mut}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    for fam in ("S", "G"):
        ps = {k: json.load(open(os.path.join(r246, "runs", f"pstar_D{D}_{fam}_k{k}.json"))) for k in (1, 2)}
        ps[3] = json.load(open(os.path.join(raw, "runs", f"pstar_D{D}_{fam}_k3.json")))
        hs = {k: ps[k]["h"] for k in (1, 2, 3)}
        S = {k: load(r246, f"D{D}_{fam}_k{k}_d1e-8")[0] for k in (1, 2)}
        S[3], s3 = load(raw, f"D{D}_{fam}_k3_d1e-8")
        noisy = {}
        st = [s3["status"]]
        for u, sd in NOISE:
            tag = f"D{D}_{fam}_k3_d1e-8_rn_u{u:g}_s{sd}"
            noisy[(u, sd)], sj = load(raw, tag)
            st.append(sj["status"])
        ok_runs = ps[3]["hi"] - ps[3]["lo"] <= 1e-14 and ps[3]["stopped"] is None and all(x == "limit" for x in st)
        print(f"\n== D = {D}, {fam}: h = {hs[1]:g}, {hs[2]:g}, {hs[3]:g}; p*(k=3) = {ps[3]['ps']:.15g}, hi - lo {ps[3]['hi'] - ps[3]['lo']:.2e}, stopped {ps[3]['stopped']}")
        print(f"[{'pass' if ok_runs else 'FAIL'}] RUNS-{D}{fam}: bisection hi - lo <= 1e-14 with no stop, and the 6 chains at their limit: {st}")
        if not ok_runs:
            bad.append(f"RUNS-{D}{fam}")
        rows = sm.band_orders({hs[k]: S[k] for k in (1, 2, 3)}, (hs[1], hs[2], hs[3]), W, 1e-8)
        E = [r[2][0] if mut == "e_coarse" else r[2][1] for r in rows]
        sc = {}
        for u in (1.0, 64.0, 1048576.0):
            vals = [smg.window_scatter(noisy[(uu, sd)], S[3], W) for uu, sd in NOISE if uu == u]
            sc[u] = [max(v[w] for v in vals) for w in range(len(W))]
        if mut == "rnr_swap":
            sc[1048576.0] = smg.window_scatter(noisy[(1.0, 1)], S[3], W)
        small = [max(sc[1.0][w], sc[64.0][w]) for w in range(len(W))]
        R = [small[w] / E[w] for w in range(len(W))]
        Rm = max(R)
        word = "reached" if Rm >= 1.0 else ("approached" if Rm >= 0.1 else "not reached")
        print("  window x+ - x+_f   E(k=1 vs 2)  E(k=2 vs 3)  order  scatter u=1   u=64        2^20        R = scatter(1, 64) / E(2 vs 3)")
        for w, (a_, b_, Ee, oo) in enumerate(rows):
            print(f"  [{a_:g}, {b_:g}]{'':<10} {Ee[0]:<12.2e} {Ee[1]:<12.2e} {oo[0]:<6.2f} {sc[1.0][w]:<12.2e} {sc[64.0][w]:<11.2e} {sc[1048576.0][w]:<11.2e} {R[w]:.3f}")
        print(f"  R-{D}{fam} (reported): R = {Rm:.3f}, floor {word} at k = 3 (#246's rule: >= 1 reached, 0.1 to 1 approached, < 0.1 not reached)")
        rnr = all(sc[1.0][w] > 0 and sc[1048576.0][w] >= 10.0 * sc[1.0][w] for w in range(len(W)))
        print(f"[{'pass' if rnr else 'FAIL'}] RNR-{D}{fam}: the 2^20 dose over the 2^-52 scatter per window: " + ", ".join(f"{sc[1048576.0][w] / max(sc[1.0][w], 1e-300):.1f}" for w in range(len(W))) + " (each >= 10)")
        if not rnr:
            bad.append(f"RNR-{D}{fam}")
        P = {k: float(S[k]["M"][S[k]["xp"] > S[k]["xp"][-1] - 1.0].mean()) for k in (1, 2, 3)}
        od = math.log2((P[1] - P[2]) / (P[2] - P[3])) if (P[1] - P[2]) / (P[2] - P[3]) > 0 else float("nan")
        print(f"  Order-{D}{fam} (reported): plateau over the last 1.0 of x+: k = 1 {P[1]:.9f}, k = 2 {P[2]:.9f}, k = 3 {P[3]:.9f}; differences {P[1] - P[2]:+.2e}, {P[2] - P[3]:+.2e}; observed order {od:.3f}")
    print(f"\nfailed {bad}; mutation {mut}")
    return 1 if bad else 0


def main():
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    if cmd == "pstar":
        pstar(o)
    elif cmd == "lanes":
        lanes(o)
    elif cmd == "analyze":
        sys.exit(analyze(o))
    elif cmd == "job":
        import runpy
        sys.argv = [os.path.join(HERE, "settled_mass_d56.py")] + sys.argv[1:]
        runpy.run_path(sys.argv[0], run_name="__main__")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
