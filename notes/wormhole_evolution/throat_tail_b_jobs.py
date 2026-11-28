#!/usr/bin/env python3
"""Run lanes of #304's ensembles through throat_tail_b.py, on Windows or POSIX (#304).

    python3 throat_tail_b_jobs.py --raw=ROOT --jobs=FILE --lane=L --nlanes=N [--dry]

FILE has one group per line, "B H K": the bisection of p*_h (B, h, bracket k) and then the pair p*_h -/+ 1e-12. Lane L takes
the groups with index i % N == L, in file order. ROOT/runs (k = 0) or ROOT/runs_k<K> holds G_B<B>/h<H>/{pstar, logs,
e12/{member, logs}}, the layout of #291. A log is never overwritten: a rerun writes .2.log, .3.log, ... A group whose pair
already ended with rc 0 is skipped, so a lane can be restarted. Each child runs at below-normal priority (Windows) or
nice 10 (POSIX), one thread. One progress line per stage on stdout.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
WRAP = os.path.join(HERE, "throat_tail_b.py")
E_PAIR = 12


def opts():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    for k in ("raw", "jobs", "lane", "nlanes"):
        if k not in o:
            raise SystemExit(__doc__)
    return o


def next_log(base):
    lg, n = base, 1
    while os.path.exists(lg):
        n += 1
        lg = base[:-4] + f".{n}.log"
    return lg


def rc_ok(logdir, stem):
    """True when the last numbered rc of stem in logdir is 0."""
    if not os.path.isdir(logdir):
        return False
    rcs = sorted((f for f in os.listdir(logdir) if f.startswith(stem) and f.endswith(".rc")), key=lambda f: (len(f), f))
    return bool(rcs) and open(os.path.join(logdir, rcs[-1])).read().strip() == "0"


def run(cmd, logdir, stem, dry):
    os.makedirs(logdir, exist_ok=True)
    lg = next_log(os.path.join(logdir, stem + ".log"))
    if dry:
        print("DRY", " ".join(cmd), ">", lg, flush=True)
        return 0
    env = dict(os.environ, NUMBA_NUM_THREADS="1", OMP_NUM_THREADS="1")
    kw = {}
    if os.name == "nt":
        kw["creationflags"] = 0x00004000                       # BELOW_NORMAL_PRIORITY_CLASS
    else:
        kw["preexec_fn"] = lambda: os.nice(10)
    with open(lg, "w") as out, open(lg[:-4] + ".err", "w") as err:
        rc = subprocess.call(cmd, stdout=out, stderr=err, env=env, cwd=HERE, **kw)
    with open(lg[:-4] + ".rc", "w") as f:
        f.write(f"{rc}\n")
    return rc


def main():
    o = opts()
    root, lane, nl, dry = o["raw"], int(o["lane"]), int(o["nlanes"]), "dry" in o
    groups = [ln.split() for ln in open(o["jobs"]) if ln.strip() and not ln.startswith("#")]
    py = sys.executable
    for i, (B, H, K) in enumerate(groups):
        if i % nl != lane:
            continue
        rd = os.path.join(root, "runs" if K == "0" else f"runs_k{K}")
        d = os.path.join(rd, f"G_B{float(B):g}", f"h{float(H):g}")
        pd, md = os.path.join(d, "pstar"), os.path.join(d, f"e{E_PAIR}", "member")
        if rc_ok(os.path.join(d, f"e{E_PAIR}", "logs"), "member"):
            print(f"{time.strftime('%F %T')} lane {lane}: B {B} h {H} k{K} already done, skipped", flush=True)
            continue
        t0 = time.time()
        if not rc_ok(os.path.join(d, "logs"), "pstar"):
            rc = run([py, WRAP, f"--B={B}", "pstar", f"--h={H}", f"--k={K}", f"--out={pd}"], os.path.join(d, "logs"), "pstar", dry)
            print(f"{time.strftime('%F %T')} lane {lane}: B {B} h {H} k{K} pstar rc={rc} {time.time() - t0:.0f} s", flush=True)
            if rc != 0:
                continue
        t1 = time.time()
        rc = run([py, WRAP, f"--B={B}", "member", f"--h={H}", f"--e={E_PAIR}", f"--k={K}", f"--out={md}", f"--pstar={rd}"],
                 os.path.join(d, f"e{E_PAIR}", "logs"), "member", dry)
        print(f"{time.strftime('%F %T')} lane {lane}: B {B} h {H} k{K} member rc={rc} {time.time() - t1:.0f} s", flush=True)
    print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)


if __name__ == "__main__":
    main()
