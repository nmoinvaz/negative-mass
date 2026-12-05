"""
Summary of #518 from the raw folder I518-rpi5: per real track the stars reached, the loss, the bracket and one line per check id (how many PASS and FAIL, the failing
lines), then the box report, the mutation reports and the queue's compute. Prints what the closing comment quotes; the output is compact_polar_follow518_output.txt.
Usage: python compact_polar_follow518_summary.py [--raw=DIR]
"""
import collections
import datetime
import glob
import json
import os
import re
import sys

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I518-rpi5"))
DEV_H = 2.0                                                         # the registered bound for the development runs


def checks(path):
    rows = []
    for line in open(path):
        m = re.match(r"(PASS|FAIL)\s+(\S+)\s+(.*)", line.rstrip())
        if m:
            rows.append(m.groups())
    return rows


print("== real tracks (plain, no plant, no mutation)")
for f in sorted(glob.glob(f"{RAW}/runs/track_*.json")):
    tr = json.load(open(f))
    name = os.path.basename(f)[:-5]
    acc = sorted(s["alpha"] for s in tr["stars"] if s.get("ok"))
    cls = collections.Counter(s.get("class") for s in tr["stars"] if s.get("ok") or s.get("class") == "undetermined")
    print(f"{name}: {tr['zero']} {tr['dir']}, {len(acc)} accepted stars {acc[0] if acc else None} .. {acc[-1] if acc else None}, reached {tr.get('reached')}, lost at {tr.get('lost_at')}, "
          f"given up at {tr.get('given_up_at')} ({tr.get('reason')}), bracket {tr.get('bracket')}, classes {dict(cls)}")
    rep = f[:-5] + ".report.txt"
    if not os.path.exists(rep):
        print("  no report yet")
        continue
    by = collections.defaultdict(list)
    for res, cid, text in checks(rep):
        by[cid].append((res, text))
    for cid, rows in by.items():
        bad = [t for r, t in rows if r == "FAIL"]
        print(f"  {cid:4s} {len(rows) - len(bad)} PASS {len(bad)} FAIL")
        for t in bad:
            print(f"       {t[:230]}")

print("\n== box report (registered boxes)")
for f in sorted(glob.glob(f"{RAW}/runs/rep_*boxes.txt")):
    print(os.path.basename(f))
    for res, cid, text in checks(f):
        if cid.startswith("B"):
            print(f"  {res} {cid} {text[:260]}")

print("\n== mutation reports: the check each must fire")
for f in sorted(glob.glob(f"{RAW}/runs/mrep_*.txt")):
    fired = [cid for res, cid, _ in checks(f) if res == "FAIL" and cid.startswith("B")]
    print(f"{os.path.basename(f)}: B checks failing {fired}")

print("\n== planted and mutation runs (report rc and the checks that FAIL; a mutation run must fire the check registered for it)")
for f in sorted(glob.glob(f"{RAW}/runs/p4*.report.txt") + glob.glob(f"{RAW}/runs/c03s_*.report.txt")):
    n = os.path.basename(f)[:-11]
    rc = open(f"{RAW}/done/{n}.rc").read().strip() if os.path.exists(f"{RAW}/done/{n}.rc") else "?"
    print(f"{n}: rc {rc}, FAIL {[cid for res, cid, _ in checks(f) if res == 'FAIL']}")
print("\n== synthetic compass and box runs, near-touch evidence (last result line of each log)")
for pat in ("synth", "synth_*", "synthbox*", "ring*", "box_dip1812_*"):
    for f in sorted(glob.glob(f"{RAW}/logs/{pat}.log")):
        n = os.path.basename(f)[:-4]
        lines = [l.rstrip() for l in open(f) if l.strip() and not l.startswith(n + " exit")]
        rc = open(f"{RAW}/done/{n}.rc").read().strip() if os.path.exists(f"{RAW}/done/{n}.rc") else "?"
        tail = lines[-2:] if n.startswith("ring") else lines[-1:]
        for l in tail:
            print(f"{n} (rc {rc}): {l[:250]}")

print("\n== compute (queue.log: summed job times, development bound included)")
start, tot, ends, open_ = {}, 0.0, 0, {}
for line in open(f"{RAW}/queue.log"):
    m = re.match(r"(\S+) (start|end) (\S+)", line)
    if m:
        t = datetime.datetime.fromisoformat(m.group(1))
        if m.group(2) == "start":
            start[m.group(3)] = open_[m.group(3)] = t
        elif m.group(3) in start:
            tot += (t - start[m.group(3)]).total_seconds()
            ends += 1
            open_.pop(m.group(3), None)
now = datetime.datetime.now().astimezone()
tot_run = sum((now - t).total_seconds() for t in open_.values())
print(f"{ends} jobs ended, {tot / 3600:.2f} h logged + {DEV_H:.2f} h development bound = {tot / 3600 + DEV_H:.2f} h of 10 h"
      + (f"; {len(open_)} still running ({', '.join(open_)}) add {tot_run / 3600:.2f} h so far" if open_ else ""))
