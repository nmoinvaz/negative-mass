"""Seconds of each rerun against the seconds in the committed log (original machine not recorded), as signed percent
change of time. Reads the raw repository's rerun/*.out (last line "exit RC, N s").

    RAW=/path/to/negative-mass-raw/I28-rpi5 python3 rerun_times.py
"""
import os
import re

RAW = os.environ.get("RAW", os.path.expanduser("~/Source/negative-mass-raw/I28-rpi5"))


def rerun_s(name):
    last = open(f"{RAW}/rerun/{name}.out").read().strip().splitlines()[-1]
    return int(re.search(r"exit \d+, (\d+) s", last).group(1))


def committed_s(path, mode):
    text = open(path).read()
    if mode == "line":  # one time at the end of each result line
        return sum(int(m) for m in re.findall(r", (\d+) s$", text, re.M))
    if mode == "amp":
        return int(re.search(r"^(\d+) s; PASS", text, re.M).group(1))
    if mode == "csv":  # the last column of the csv is the seconds
        return sum(int(l.split(",")[-1]) for l in text.splitlines() if l.strip())
    if mode == "fast":
        return sum(int(m) for m in re.findall(r"\[(\d+) s\]", text))


rows = []
for D in (4, 6, 10):
    for e in ("0.05", "0.1", "0.2", "0.3"):
        rows.append((f"charged_scan_D{D}_e{e}.log", f"cs_D{D}_e{e}", "line"))
for D in (4, 10):
    rows.append((f"charged_cloud_D{D}.log", f"cloud_D{D}", "line"))
for D in (8, 10, 12, 16, 20):
    rows.append((f"amp_check_D{D}.log", f"amp_D{D}", "amp"))
rows += [("largeD_roots_a.csv", "roots_a", "csv"), ("largeD_roots_b.csv", "roots_b", "csv"), ("fast_check.log", "fast_check", "fast")]
print(f"{'committed log':32s} {'committed s':>11s} {'rerun s':>8s} {'change':>8s}")
for path, job, mode in rows:
    old, new = committed_s(path, mode), rerun_s(job)
    print(f"{path:32s} {old:11d} {new:8d} {100 * (new - old) / old:+7.1f}%")
