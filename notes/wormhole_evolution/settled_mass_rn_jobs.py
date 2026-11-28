#!/usr/bin/env python3
"""Run lanes of #285's roundoff realizations through settled_mass_rn.py, on Windows or POSIX (#285).

    python3 settled_mass_rn_jobs.py --raw=ROOT --jobs=FILE --lane=L --nlanes=N --pstar=ROOT267|self [--runs=NAME] [--dry]

FILE has one group per line, "U S H E": family G at D = 4, B = 0.1, the chain job (#41's settled mass at p*_h - 10^-e) and the pair
p*_h -/+ 10^-e (the member), both with the roundoff realization (noise U x 2^-52, seed S), p*_h from #267's stored bisection (--pstar).
A group "U S H pstar" instead bisects p*_h itself with that realization (#267's `pstar` stage) into ROOT/runs/n<U>_s<S>/G_B0.1/h<H>/pstar.
--pstar=self takes each group's p*_h from that realization's own bisection, ROOT/runs/n<U>_s<S> (the pstar groups' output), and
--runs=NAME writes under ROOT/NAME instead of ROOT/runs (default runs).
Lane L takes the groups with index i % N == L, in file order. ROOT/runs/n<U>_s<S>/G_B0.1/h<H>/e<E>/{chain, member, logs}. A log is never overwritten: a rerun writes .2.log, .3.log, ... A group whose pair
already ended with rc 0 is skipped, so a lane can be restarted. Each child runs at below-normal priority (Windows) or
nice 10 (POSIX), one thread. One progress line per stage on stdout.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
WRAP = os.path.join(HERE, "settled_mass_rn.py")


def opts():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    for k in ("raw", "jobs", "lane", "nlanes", "pstar"):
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
    for i, (U, S, H, E) in enumerate(groups):
        if i % nl != lane:
            continue
        tag = f"n{float(U):g}_s{int(S)}"
        hd = os.path.join(root, o.get("runs", "runs"), tag, "G_B0.1", f"h{float(H):g}")
        pst = os.path.join(root, "runs", tag) if o["pstar"] == "self" else o["pstar"]
        if E == "pstar":
            logs = os.path.join(hd, "logs")
            if rc_ok(logs, "pstar"):
                print(f"{time.strftime('%F %T')} lane {lane}: n{U} s{S} h {H} pstar already done, skipped", flush=True)
                continue
            t0 = time.time()
            rc = run([py, WRAP, f"--noise={U}", f"--seed={S}", "pstar", f"--h={H}", f"--out={os.path.join(hd, 'pstar')}"], logs, "pstar", dry)
            print(f"{time.strftime('%F %T')} lane {lane}: n{U} s{S} h {H} pstar rc={rc} {time.time() - t0:.0f} s", flush=True)
            continue
        d = os.path.join(hd, f"e{int(E)}")
        logs = os.path.join(d, "logs")
        if rc_ok(logs, "member") and rc_ok(logs, "job"):
            print(f"{time.strftime('%F %T')} lane {lane}: n{U} s{S} h {H} e{E} already done, skipped", flush=True)
            continue
        for stage in ("job", "member"):
            if rc_ok(logs, stage):
                continue
            t0 = time.time()
            out = os.path.join(d, "chain" if stage == "job" else "member")
            rc = run([py, WRAP, f"--noise={U}", f"--seed={S}", stage, f"--h={H}", f"--e={E}", f"--out={out}", f"--pstar={pst}"], logs, stage, dry)
            print(f"{time.strftime('%F %T')} lane {lane}: n{U} s{S} h {H} e{E} {stage} rc={rc} {time.time() - t0:.0f} s", flush=True)
    print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)


if __name__ == "__main__":
    main()
