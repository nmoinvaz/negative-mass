#!/usr/bin/env python3
"""
Numbers of record for #551 from the raw folder: the job table with exit codes, the counted compute, and the step-2
classes with their check ids.  Reads only files of the raw folder; evaluates no D.

  python3 compact_polar_touch551_summary.py [--raw=DIR] [--verdict=runs/verdict.json] [--verdict-reg=runs/verdict_registered.json] [--dev=1800]

Status: numerical evidence.
"""
import argparse
import datetime as dt
import glob
import json
import os
import re
import sys

RAW = os.path.expanduser("~/Source/negative-mass-raw/I551-rpi5")


def parse_queue(path):
    """(name, seconds, rc) per finished job, pairing each `end` with the latest unmatched `start` of its name."""
    open_, jobs = {}, []
    for ln in open(path):
        m = re.match(r"(\S+) (start|end) (\S+)(?: rc=(\d+))?", ln)
        if not m:
            continue
        t = dt.datetime.fromisoformat(m.group(1))
        if m.group(2) == "start":
            open_[m.group(3)] = t
        elif m.group(3) in open_:
            jobs.append((m.group(3), (t - open_.pop(m.group(3))).total_seconds(), int(m.group(4))))
    return jobs, sorted(open_)


def commands(raw):
    cmds = {}
    for p in sorted(glob.glob(os.path.join(raw, "lists", "*.txt"))):
        for ln in open(p):
            if "|" in ln and not ln.startswith("#"):
                n, c = ln.rstrip("\n").split("|", 1)
                cmds[n] = c
    return cmds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--verdict", default="runs/verdict.json")
    ap.add_argument("--verdict-reg", default="runs/verdict_registered.json")
    ap.add_argument("--dev", type=float, default=1800.0)
    a = ap.parse_args()
    jobs, running = parse_queue(os.path.join(a.raw, "queue.log"))
    cmds = commands(a.raw)
    tot = sum(s for _, s, _ in jobs)
    print("== jobs (queue.log) ==")
    print(f"{'job':34s} {'kind':9s} {'rc':>3s} {'seconds':>8s}  note")
    for n, s, rc in jobs:
        c = cmds.get(n, "")
        mut = "--mutate=" in c or re.search(r"_(ray_real|no_V|pts_rotate)$", n)
        kind = "mutation" if mut else ("planted" if (" synth" in c or " plant2" in c or " plant3" in c) else "real")
        note = ""
        if rc == 143:
            note = "stopped by PID (not a result)"
        elif rc == 4:
            note = "gated (no D evaluated)"
        elif n == "dose_ref_ray_real":
            note = "mutated data; the check is dosecheck_ray_real"
        elif kind == "mutation":
            note = "fired" if rc == 1 else "DID NOT FIRE"
        elif rc:
            note = "failed checks of a %s run, reported" % kind
        print(f"{n:34s} {kind:9s} {rc:3d} {s:8.0f}  {note}")
    if running:
        print("still running:", ", ".join(running))
    print(f"\ncounted compute: {tot:.0f} s logged ({tot / 3600:.2f} h) + {a.dev:.0f} s dev bound = {(tot + a.dev) / 3600:.2f} h of 6 h")
    for tag, rel in (("amended: route-3 records, post hoc", a.verdict), ("registered: registered-secant records", a.verdict_reg)):
        vp = os.path.join(a.raw, rel)
        if not os.path.exists(vp):
            continue
        v = json.load(open(vp))
        print(f"\n== step 2: classes, {tag} ({rel}) ==")
        print(f"{'alpha_0':>8s} {'Re s':>12s} {'Im s':>14s}  class         failed")
        for r in v["rows"]:
            f = ",".join(c["id"] for c in r["checks"] if not c["ok"])
            noroot = "  (R1 failed: s is the compass estimate or an unconverged secant point, not a root)" if "R1" in f.split(",") else ""
            print(f"{r['alpha']:8.4f} {r['s'][0]:+12.4e} {r['s'][1]:14.10f}  {r['cls']:13s} {f}{noroot}")
        print("brackets:", json.dumps(v["brackets"]) if v["brackets"] else "none")
        print("counts:", json.dumps(v["counts"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
