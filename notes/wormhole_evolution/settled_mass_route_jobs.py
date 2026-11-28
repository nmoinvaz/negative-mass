#!/usr/bin/env python3
"""Run lanes of #283's route points through settled_mass_route.py, on Windows or POSIX (#297).

    python3 settled_mass_route_jobs.py --raw=ROOT --jobs=FILE --lane=L --nlanes=N [--dry]
    python3 settled_mass_route_jobs.py --stage ARGS...      (internal: one stage of settled_mass_route.py, with the Windows stub)

FILE has one group per line, "B XC W H LO HI" (#283's jobs_rec.txt format): the route point (normal pulse B, centre XC, width W)
at step H, the bisection of p*_h inside (LO, HI), #41's chain at p*_h - 1e-8 and the pair p*_h -/+ 1e-8, in that order, into
ROOT/runs/R_B<B>_xc<XC>_w<W>/h<H>/{pstar, chain, member, logs} (#283's layout). Lane L takes the groups with index i % N == L; a
stage whose last rc is 0 is skipped and a log is never overwritten (#285's `settled_mass_rn_jobs.run`). On Windows each stage gets
`resource` from the peak working set (#286's `settled_mass_b_x40.win_resource`); nothing else changes.
"""
import os
import runpy
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def stage(argv):
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    sys.argv = [os.path.join(HERE, "settled_mass_route.py")] + argv
    runpy.run_path(sys.argv[0], run_name="__main__")


def tag(B, XC, W):
    return f"R_B{float(B):g}_xc{float(XC):g}_w{float(W):g}"


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--stage":
        stage(sys.argv[2:])
        return
    import settled_mass_rn_jobs as rj
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    for k in ("raw", "jobs", "lane", "nlanes"):
        if k not in o:
            raise SystemExit(__doc__)
    root, lane, nl, dry = o["raw"], int(o["lane"]), int(o["nlanes"]), "dry" in o
    runs = os.path.join(root, "runs")
    groups = [ln.split() for ln in open(o["jobs"]) if ln.strip() and not ln.startswith("#")]
    me = os.path.abspath(__file__)
    for i, (B, XC, W, H, LO, HI) in enumerate(groups):
        if i % nl != lane:
            continue
        d = os.path.join(runs, tag(B, XC, W), f"h{float(H):g}")
        logs = os.path.join(d, "logs")
        route = f"--route={B},{XC},{W}"
        for st, out in (("pstar", "pstar"), ("job", "chain"), ("member", "member")):
            if rj.rc_ok(logs, st):
                continue
            extra = [f"--bracket={LO},{HI}"] if st == "pstar" else [f"--pstar={runs}"]
            t0 = time.time()
            rc = rj.run([sys.executable, me, "--stage", st, route, f"--h={H}", f"--out={os.path.join(d, out)}"] + extra, logs, st, dry)
            print(f"{time.strftime('%F %T')} lane {lane}: {tag(B, XC, W)} h {H} {st} rc={rc} {time.time() - t0:.0f} s", flush=True)
            if rc != 0:
                break
    print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)


if __name__ == "__main__":
    main()
