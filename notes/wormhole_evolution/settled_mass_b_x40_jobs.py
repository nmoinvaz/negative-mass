#!/usr/bin/env python3
"""Run lanes of #286 part 1 through settled_mass_b_x40.py (X = 40, dxp = 18), on Windows or POSIX (#286).

    python3 settled_mass_b_x40_jobs.py --raw=ROOT --jobs=FILE --lane=L --nlanes=N [--dry]

FILE has one group per line, "B H": the bisection of p*_h (pstar), #41's chain at p*_h - 1e-8 (job) and the pair p*_h -/+ 1e-8
(member), in that order, into ROOT/runs/G_B<B>/h<H>/{pstar, chain, member, logs}, the layout #266's loaders read. Lane L takes the
groups with index i % N == L; a stage whose last rc is 0 is skipped, and a log is never overwritten (#285's
`settled_mass_rn_jobs.run`: one thread, below-normal priority or nice 10).
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_rn_jobs as rj      # noqa: E402

WRAP = os.path.join(HERE, "settled_mass_b_x40.py")


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    for k in ("raw", "jobs", "lane", "nlanes"):
        if k not in o:
            raise SystemExit(__doc__)
    root, lane, nl, dry = o["raw"], int(o["lane"]), int(o["nlanes"]), "dry" in o
    groups = [ln.split() for ln in open(o["jobs"]) if ln.strip() and not ln.startswith("#")]
    runs = os.path.join(root, "runs")
    for i, (B, H) in enumerate(groups):
        if i % nl != lane:
            continue
        d = os.path.join(runs, f"G_B{float(B):g}", f"h{float(H):g}")
        logs = os.path.join(d, "logs")
        for stage, out in (("pstar", "pstar"), ("job", "chain"), ("member", "member")):
            if rj.rc_ok(logs, stage):
                continue
            t0 = time.time()
            cmd = [sys.executable, WRAP, stage, f"--B={B}", f"--h={H}", f"--out={os.path.join(d, out)}"] + ([] if stage == "pstar" else [f"--pstar={runs}"])
            rc = rj.run(cmd, logs, stage, dry)
            print(f"{time.strftime('%F %T')} lane {lane}: B {B} h {H} {stage} rc={rc} {time.time() - t0:.0f} s", flush=True)
            if rc != 0:
                break
    print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)


if __name__ == "__main__":
    main()
