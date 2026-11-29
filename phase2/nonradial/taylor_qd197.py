#!/usr/bin/env python3
"""#197: #114's capped row (l, gamma) = (5, 6000) from #186's crate in quad-double, all five variants, against double-double.

    python taylor_qd197.py run --lane=dd --jsonl-dir=DIR [--gamma=G]                 the five variants in dd, one process (minutes)
    python taylor_qd197.py run --lane=qd --variant=K --jsonl-dir=DIR [--gamma=G]     one variant in qd, K in base, tol, phi, r90, r0
    python taylor_qd197.py analyze --jsonl-dir=DIR [--gamma=G] [--ref=FILE] [--mutate=NAME]

Every run is #187's taylor_polar.get_rows, unchanged: it streams the crate's JSON lines to DIR/rows_l5_<lane>[_<K>].jsonl and resumes at
the next record. `analyze` reads those files only and runs nothing. Checks (declared in the raw README before the qd runs):
  QD    for each variant, |D_qd / D_dd - 1| <= 1e-20 (the issue's bar);
  CTRL  the dd value at the Taylor tol 1e-12 (variant `tol`) against qd's base differs by more than the bar, so QD can fail on a
        real difference (#187's E1 put dd's tol against dd's base at 1.4e-14).
Printed, not gated: this machine's dd strings against #187's stored ones (--ref, I187-mac/jsonl/rows_l5_dd.jsonl), and the wall times.
Mutation: scale (D_qd x (1 + 1e-18): QD fails). Exit 1 when a check fails.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
L, BAR, VKEYS = 5, 1e-20, ("base", "tol", "phi", "r90", "r0")


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def path(d, lane, k=None):
    return os.path.join(d, f"rows_l{L}_{lane}" + (f"_{k}" if k else "") + ".jsonl")


def records(p, gamma):
    out = {}
    if os.path.exists(p):
        for line in open(p):
            if line.startswith("{"):
                o = json.loads(line)
                if o.get("cmd") == "row" and o["gamma"] == gamma:
                    out[o["variant"]] = o
    return out


def run(o):
    sys_argv, sys.argv = sys.argv, sys.argv[:1]
    import taylor_polar as tp
    sys.argv = sys_argv
    tp.JDIR = o["jsonl-dir"]
    os.makedirs(tp.JDIR, exist_ok=True)
    if not os.path.exists(tp.BIN):
        tp.build()
    g, lane = float(o.get("gamma", 6000.0)), o["lane"]
    t0 = time.time()
    if lane == "dd":
        setup, got = tp.get_rows(L, [g], "dd", list(VKEYS))
    else:
        k = o["variant"]
        assert k in VKEYS, k
        setup, got = tp.get_rows(L, [g], lane, [k], tag=f"_{k}")
    print(json.dumps(dict(cmd="run", lane=lane, gamma=g, variant=o.get("variant"), records=len(got), secs=round(time.time() - t0, 1))), flush=True)


def analyze(o):
    import mpmath as mp
    mp.mp.dps = 80
    d, g, mut = o["jsonl-dir"], float(o.get("gamma", 6000.0)), o.get("mutate")
    dd = records(path(d, "dd"), g)
    qd = {k: records(path(d, "qd", k), g).get(k) for k in VKEYS}
    print(f"taylor_qd197.py analyze: l = {L}, gamma = {g:g}, {d}, mutation {mut}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    missing = [k for k in VKEYS if k not in dd] + [f"qd_{k}" for k in VKEYS if qd[k] is None]
    if missing:
        print(f"missing records: {missing}")
        return 1
    D = {k: mp.mpf(dd[k]["d"]) for k in VKEYS}
    Q = {k: mp.mpf(qd[k]["d"]) * (1 + mp.mpf("1e-18") if mut == "scale" else 1) for k in VKEYS}
    print("  variant  D (qd)                                                              |D_qd/D_dd - 1|  wall dd, qd (s)")
    rel = {}
    for k in VKEYS:
        rel[k] = abs(Q[k] / D[k] - 1)
        print(f"  {k:<7}  {mp.nstr(Q[k], 64):<68}  {float(rel[k]):.2e}        {dd[k].get('wall', float('nan')):.0f}, {qd[k].get('wall', float('nan')):.0f}")
    ok_qd = all(v <= BAR for v in rel.values())
    ctrl = abs(D["tol"] / Q["base"] - 1)
    ok_ctrl = ctrl > BAR
    print(f"[{'pass' if ok_qd else 'FAIL'}] QD: max |D_qd/D_dd - 1| over the five variants {float(max(rel.values())):.2e} (bar {BAR:.0e})")
    print(f"[{'pass' if ok_ctrl else 'FAIL'}] CTRL: |D_dd(tol 1e-12) / D_qd(base) - 1| = {float(ctrl):.2e}, which must exceed the bar {BAR:.0e}")
    ref = o.get("ref")
    if ref and os.path.exists(ref):
        r = records(ref, g)
        same = [k for k in VKEYS if k in r and r[k]["d"] == dd[k]["d"]]
        diff = {k: float(abs(mp.mpf(r[k]["d"]) / D[k] - 1)) for k in VKEYS if k in r and k not in same}
        print(f"  printed, not gated: dd here against {ref}: equal as strings {same}; differ {', '.join(f'{k} {v:.1e}' for k, v in diff.items()) or 'none'}")
    bad = [n for n, ok in (("QD", ok_qd), ("CTRL", ok_ctrl)) if not ok]
    print(f"\n2 checks, {len(bad)} failed {bad}; mutation {mut}")
    return 1 if bad else 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    if cmd == "run":
        run(o)
    elif cmd == "analyze":
        sys.exit(analyze(o))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
