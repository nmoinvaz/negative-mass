#!/usr/bin/env python3
"""
Numbers of record for #552 from the raw folder: the job table with exit codes, the counted compute, the stars of every real chain with
their class, the pass-2 records (ring and box counts), the controls and their mutations, the A2 re-run comparison and the c3scale diagnostic.
Reads only files of the raw folder; evaluates no D.

  python3 compact_polar_upper552_summary.py [--raw=DIR] [--dev=3600] > compact_polar_upper552_output.txt

Status: numerical evidence.
"""
import argparse
import datetime as dt
import glob
import json
import os
import re

RAW = os.path.expanduser("~/Source/negative-mass-raw/I552-rpi5")
CAP_H = 8.0
REAL = ("up", "up110", "c04")                    # zero names of the chains of record (plants carry a `plant`)
PAIRS = [("up_anchor110", "up_anchor110_a2"), ("up_anchor130", "up_anchor130_a2"), ("p5", "p5_a2"), ("p6_seed", "p6_a2"), ("up_down2", "up_down3"), ("up_down3", "up_down4"), ("up_down4", "up_down5")]
ROOT_BAR = 1e-11


def parse_queue(path):
    """(name, seconds, rc) per finished job, pairing each `end` with the latest unmatched `start` of its name; the unmatched names are running"""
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
    return jobs, open_


def commands(raw):
    cmds = {}
    for p in sorted(glob.glob(os.path.join(raw, "lists", "*.txt"))):
        for ln in open(p):
            if "|" in ln and not ln.startswith("#"):
                n, c = ln.rstrip("\n").split("|", 1)
                cmds[n] = c
    return cmds


def load(raw, name):
    p = os.path.join(raw, "runs", name + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def accepted(tr):
    return [s for s in tr["stars"] if s.get("ok")]


def real_tracks(raw):
    """the track records of the chains of record: real zeros, no plant, no mutation, not a dev run, window parameters as declared (F9)"""
    out = []
    for p in sorted(glob.glob(os.path.join(raw, "runs", "up_*.json"))):
        tr = json.load(open(p))
        if "stars" not in tr or tr.get("plant") or tr.get("mutate") or tr.get("rmut") or tr["zero"] not in REAL:
            continue
        out.append((os.path.basename(p)[:-5], tr))
    return out


def report_checks(raw, name):
    p = os.path.join(raw, "runs", name + ".report.txt")
    if not os.path.exists(p):
        return None
    return [(ln[:4], ln[6:].split(" ", 1)[0], ln[6:].strip()) for ln in open(p) if ln[:4] in ("PASS", "FAIL")]


def kind(name, cmd):
    if "--mutate=" in cmd or "--qmut=" in cmd or "--smut=" in cmd or "--rmut=" in cmd or "--amut=" in cmd or "--win-frac=" in cmd or re.search(r"_(shift|conj|coarse|w_fixed|sign_flip|root_last)$", name):
        return "mutation"
    if "--plant=" in cmd:
        return "plant"
    if name.startswith("dev_"):
        return "dev"
    if name.startswith(("synth", "selftest", "qcheck", "p3")):
        return "control"
    return "real"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--dev", type=float, default=3600.0, help="declared bound for development runs, seconds")
    a = ap.parse_args()
    raw = a.raw
    jobs, running = parse_queue(os.path.join(raw, "queue.log"))
    cmds = commands(raw)
    now = dt.datetime.now().astimezone()
    run_s = [(n, (now - t).total_seconds()) for n, t in running.items()]
    tot = sum(s for _, s, _ in jobs) + sum(s for _, s in run_s)
    print("== jobs (queue.log) ==")
    print(f"{'job':30s} {'kind':9s} {'rc':>3s} {'minutes':>8s}")
    for n, s, rc in jobs:
        print(f"{n:30s} {kind(n, cmds.get(n, '')):9s} {rc:3d} {s / 60:8.1f}")
    for n, s in run_s:
        print(f"{n:30s} {'running':9s} {'':>3s} {s / 60:8.1f}")
    print(f"counted compute {tot / 3600:.2f} h (sum of end - start over every lane) + declared dev bound {a.dev / 3600:.2f} h = {(tot + a.dev) / 3600:.2f} h of the {CAP_H:g} h cap")

    print("\n== stars of the chains of record (accepted, per chain) ==")
    seen = {}
    for name, tr in real_tracks(raw):
        p = tr["params"]
        print(f"{name}: zero {tr['zero']}, {tr['dir']}, start {tr['start']}, reached {tr.get('reached')}, lost_at {tr.get('lost_at')}, given_up_at {tr.get('given_up_at')}, reason {tr.get('reason')}")
        print(f"  WIN_FRAC {p['WIN_FRAC']} WIN_CAP {p['WIN_CAP']} WIN_RING {p['WIN_RING']} RING_FIT {p.get('RING_FIT', 'n/a')}  seed {tr.get('seed')}")
        print(f"  {'alpha_0':>8s} {'Re s':>14s} {'Im s':>14s} {'1 - w':>9s} {'1-w-Im s':>9s} {'|D|':>9s} {'class':>12s} {'spread':>9s}  compass")
        for s in accepted(tr):
            c = s.get("compass", {})
            cm = "start" if s.get("start") else (f"A5 shift {c['a5']['shift']:.2e} > 1e-9" if c.get("a5") else ("ok" if c.get("ok") else "FAIL"))
            omw = s["wring"] / p["WIN_RING"]                                  # 1 - w, the branch point's height; wring = WIN_RING (1 - w)
            print(f"  {s['alpha']:8.4f} {s['s'][0]:+14.6e} {s['s'][1]:14.10f} {omw:9.5f} {omw - s['s'][1]:9.5f} {s['absD']:9.2e} {str(s.get('class')):>12s} {s.get('spread', float('nan')):9.2e}  {cm}")
            seen.setdefault(round(s["alpha"], 4), []).append((name, s))
        stop = [x for x in tr["attempts"] if not x.get("ok") and x.get("guess") and x.get("reason") in ("window", "nonconv", "jump", "ratio", "timeout")]
        if stop and (tr.get("lost_at") or tr.get("given_up_at")):
            x = stop[-1]
            omw = x["wring"] / p["WIN_RING"]
            print(f"  stopping attempt {x['alpha']:.4f} ({x['reason']}, h {x['h']:.5f}): guess Re s {x['guess'][0]:+.4e}, Im s {x['guess'][1]:.5f}; 1 - w {omw:.5f}, guard wring {x['wring']:.5f}; guess Im s - (1 - w) {x['guess'][1] - omw:+.5f}")
        ck = report_checks(raw, name)
        if ck is not None:
            fails = [c[2][:150] for c in ck if c[0] == "FAIL"]
            print(f"  checks: {len(ck) - len(fails)} of {len(ck)} pass" + ("; FAIL: " + " | ".join(fails) if fails else ""))

    print("\n== pass 2 (ring winding at rtol 1e-10 / 1e-12, two boxes, class) ==")
    for p in sorted(glob.glob(os.path.join(raw, "runs", "star_*.json"))):
        r = json.load(open(p))
        if r.get("mutate"):
            continue
        z = r["root"]["s"]
        rings = "/".join(f"{r['ring'][t]['wind']:+.3f}" for t in sorted(r["ring"], reverse=True)) if r.get("ring") else "-"
        box = "-"
        if r.get("box"):
            box = "  ".join(f"{t}: R {r['box'][t]['R']['count']:.3f} L {r['box'][t]['L']['count']:.3f} (W {r['box'][t]['W']:.2e})" for t in sorted(r["box"], reverse=True))
        print(f"  {r['alpha']:.4f}  Re s {z[0]:+.6e}  class {r.get('class')}  ring {rings}  box {box}")

    print("\n== controls and mutations (a mutation must fail its target) ==")
    for name in sorted(set(list(cmds) + [os.path.basename(p)[:-5] for p in glob.glob(os.path.join(raw, "runs", "*.report.txt"))])):
        k = kind(name, cmds.get(name, ""))
        if name.startswith("dev_") or k not in ("mutation", "plant", "control"):
            continue
        ck = report_checks(raw, name.replace(".report", ""))
        rc = next((rc for n, _, rc in jobs if n == name), None)
        if ck is None:
            print(f"  {name:28s} {k:9s} rc {rc}")
            continue
        fails = [c[1] for c in ck if c[0] == "FAIL"]
        print(f"  {name:28s} {k:9s} rc {rc}  {len(ck) - len(fails)} of {len(ck)} checks pass; failing: {', '.join(fails) if fails else 'none'}")

    print("\n== A2 re-runs against the pre-A2 records (bar: accepted roots equal to %.0e) ==" % ROOT_BAR)
    for pre, post in PAIRS:
        t0, t1 = load(raw, pre), load(raw, post)
        if t0 is None or t1 is None:
            print(f"  {pre} vs {post}: not both present")
            continue
        s0 = {round(s["alpha"], 4): s for s in accepted(t0)}
        worst, n = 0.0, 0
        for s in accepted(t1):
            o = s0.get(round(s["alpha"], 4))
            if o is not None:
                n += 1
                worst = max(worst, abs(complex(*s["s"]) - complex(*o["s"])))
        print(f"  {pre} vs {post}: {n} common stars, max |difference| {worst:.2e}  {'PASS' if n and worst <= ROOT_BAR else 'FAIL'}")

    print("\n== c3scale (stage-1 phase fit about the accepted root against ring radius) ==")
    for nm in ("dev_c3scale", "dev_c3scale_prodq"):
        d = load(raw, nm)
        if d:
            print(f"  {nm}: " + json.dumps(d, default=float)[:600])

    print("\n== sign of Re s along the upper zero (bracket) ==")
    pts = sorted({al: s["s"][0] for al, lst in seen.items() for _, s in lst[-1:]}.items())
    for (a0, r0), (a1, r1) in zip(pts, pts[1:]):
        if (r0 > 0) != (r1 > 0):
            print(f"  sign change between {a0:.4f} ({r0:+.4e}) and {a1:.4f} ({r1:+.4e})")
    if not any((r0 > 0) != (r1 > 0) for (_, r0), (_, r1) in zip(pts, pts[1:])):
        print("  no sign change among the accepted stars" + (f" ({pts[0][0]:.4f} to {pts[-1][0]:.4f})" if pts else ""))


if __name__ == "__main__":
    main()
