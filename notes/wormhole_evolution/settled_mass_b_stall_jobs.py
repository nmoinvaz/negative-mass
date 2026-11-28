#!/usr/bin/env python3
"""Run lanes of #266's stall scan (settled_mass_b.py stallscan) one (h, B) at a time, on Windows or POSIX (#286).

    python3 settled_mass_b_stall_jobs.py --raw=ROOT --jobs=FILE --lane=L --nlanes=N [--dry]

FILE has one group per line, "H B": p*_h of family G at D = 4 and normal amplitude B bisected to hi - lo <= 1e-12, then the lifetimes
T at p*_h -/+ 1e-6 and 1e-8 (#266's `stallscan`, unchanged). The output is ROOT/runs/stallscan_B<B>_h<H>/stallscan_h<H>.json, which
#266's `stallscan_report` reads, with its log, err and rc beside it. Lane L takes the groups with index i % N == L in file order; a
group whose last rc is 0 is skipped, and a log is never overwritten (#285's `settled_mass_rn_jobs.run`).
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_rn_jobs as rj      # noqa: E402  (run, rc_ok: logs numbered, below-normal priority or nice 10, one thread)

DRIVER = os.path.join(HERE, "settled_mass_b.py")


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    for k in ("raw", "jobs", "lane", "nlanes"):
        if k not in o:
            raise SystemExit(__doc__)
    root, lane, nl, dry = o["raw"], int(o["lane"]), int(o["nlanes"]), "dry" in o
    groups = [ln.split() for ln in open(o["jobs"]) if ln.strip() and not ln.startswith("#")]
    for i, (H, B) in enumerate(groups):
        if i % nl != lane:
            continue
        d = os.path.join(root, "runs", f"stallscan_B{float(B):g}_h{float(H):g}")
        if rj.rc_ok(d, "stallscan"):
            print(f"{time.strftime('%F %T')} lane {lane}: h {H} B {B} already done, skipped", flush=True)
            continue
        t0 = time.time()
        rc = rj.run([sys.executable, DRIVER, "stallscan", f"--h={H}", f"--B={B}", f"--out={d}"], d, "stallscan", dry)
        print(f"{time.strftime('%F %T')} lane {lane}: h {H} B {B} rc={rc} {time.time() - t0:.0f} s", flush=True)
    print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)


if __name__ == "__main__":
    main()
