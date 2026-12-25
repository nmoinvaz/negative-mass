"""
#116 step 1: the checks and controls of `taylor_polar.py --complex` rerun on rpi5 (aarch64) against the stored output of #188
(taylor_complex_output.txt, Apple M5).  For every run the verdict of each CHECK line is read, keyed by (mutate, check name), and
the two machines are compared; the wall of each run is the "Elapsed (wall clock)" line of its .err file.

  python step1_compare_i116.py RAW/I116-rpi5 [--stored=taylor_complex_output.txt] [--mutate=flip]

Exit status 1 when a (mutate, check) verdict differs, when a stored key is missing here (and was not declared as not rerun),
or when a control did not fail every targeted check.  --mutate=flip reads one stored PASS as FAIL: the comparison must exit 1.
"""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NOT_RERUN_RUNS = ("11",)    # run_11 of the stored file, #186's default-mode checks: not rerun on rpi5 (declared on the issue)


def parse(path_or_text, text=False, runs=None):
    """{(mutate, check): verdict}; runs, when given, collects {run name: (check keys, wall)} from the stored file's `run_NN_name:` sections"""
    src = path_or_text if text else open(path_or_text, encoding="utf-8").read()
    out, mut, cur = {}, None, None
    for ln in src.splitlines():
        m = re.match(r"(run_(\d\d)_\S+?):", ln)
        if m and runs is not None:
            cur = m.group(2)
            runs[cur] = dict(name=m.group(1), keys=[], wall=None)
        m = re.match(r"exit \d+, wall ([0-9.]+) s", ln)
        if m and runs is not None and cur in runs:
            runs[cur]["wall"] = float(m.group(1))
        m = re.match(r"# taylor_polar\.py --complex: start .*mutate = ([A-Za-z0-9_]+)", ln)
        if m:
            mut = None if m.group(1) == "None" else m.group(1)
            continue
        m = re.match(r"CHECK ([A-Za-z0-9_\[\]-]+): (PASS|FAIL|SKIP)", ln)
        if m:
            out[(mut, m.group(1))] = m.group(2)
            if runs is not None and cur in runs:
                runs[cur]["keys"].append((mut, m.group(1)))
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    rawd = args[0]
    sruns = {}
    stored = parse(opt.get("stored", os.path.join(HERE, "taylor_complex_output.txt")), runs=sruns)
    skip = {k for n in NOT_RERUN_RUNS for k in sruns[n]["keys"]}
    here = {}
    walls = {}
    for f in sorted(glob.glob(os.path.join(rawd, "run_[0-9][0-9]_*.log"))):
        name = os.path.basename(f)[:-4]
        if not os.path.exists(f[:-4] + ".rc"):
            continue
        txt = open(f, encoding="utf-8", errors="replace").read()
        here.update(parse(txt, text=True))
        e = f[:-4] + ".err"
        w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", open(e, errors="replace").read()) if os.path.exists(e) else None
        walls[name] = w.group(1) if w else "?"
        for ln in txt.splitlines():
            m = re.match(r"CONTROL ([A-Za-z0-9_]+): (.*)", ln)
            if m:
                here[("control", m.group(1))] = "PASS" if "every targeted check failed" in m.group(2) else "FAIL"
    if opt.get("mutate") == "flip":
        k = next(k for k, v in sorted(stored.items(), key=str) if v == "PASS" and k[0] is None and k in here)
        stored[k] = "FAIL"
        print(f"# mutation flip: stored {k} read as FAIL")
    keys = sorted(set(stored) | set(here), key=lambda k: (str(k[0]), k[1]))
    diff, missing_here, extra_here = [], [], []
    rows = []
    for k in keys:
        a, b = stored.get(k), here.get(k)
        rows.append((k, a, b))
        if a is not None and b is not None and a != b:
            diff.append(k)
        elif b is None and k[0] != "control" and k not in skip:
            missing_here.append(k)
        elif a is None and k[0] != "control":
            extra_here.append(k)
    print("| mutate | check | Mac (stored) | rpi5 |")
    print("|---|---|---|---|")
    for k, a, b in rows:
        if k[0] == "control":
            continue
        print(f"| {k[0] or '-'} | {k[1]} | {a or 'not in file'} | {b or 'not run'} |")
    ctl_bad = [k[1] for k, v in here.items() if k[0] == "control" and v != "PASS"]
    nctl = sum(1 for k in here if k[0] == "control")
    print()
    print("| run | wall rpi5 | wall Mac (stored) |")
    print("|---|---|---|")
    for n, w in walls.items():
        sw = sruns.get(n[4:6], {}).get("wall")
        print(f"| {n} | {w} | {f'{sw:.0f} s' if sw is not None else '-'} |")
    print()
    print(f"verdict keys: {len(stored)} stored, {len(here) - nctl} here; differ {len(diff)}: {diff}; stored but not run here {len(missing_here)}: {missing_here}; "
          f"declared not rerun (run_{', run_'.join(NOT_RERUN_RUNS)} of the stored file) {len(skip)}; here but not stored {len(extra_here)}: {extra_here}; controls {nctl}, not every targeted check failed in {ctl_bad}")
    bad = bool(diff) or bool(ctl_bad) or bool(missing_here) or bool(extra_here)
    print("RESULT: " + ("DIFFERENCES" if bad else "all verdicts equal where both ran"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
