#!/usr/bin/env python3
"""bitident.py CMD ...: B0 and BI of "Thin-wall stars (#355)" (phase2/nonradial/taylor_polar.md): the default path is the base's, bit for bit.

  stored BIN --out DIR            B0 (a) and (b): `star` pc and zc, and `starsteps rend=62`, against `I196-mac/crate_star_steps.jsonl`
  hashes BIN --out DIR            B0 (d): `jtablehash` of the six cases against the table hashes of `I288-negative-mass-sprite2/C1b_hash_bh_default_bh_libtable_new.log`
  same BASE NEW --out DIR [--mutate M]
                                  BI: the commands below on both binaries, every field but the times equal, as strings; --mutate passes mutate=M to NEW only
  mutated NEW --out DIR           the control of B0 (a), (b): `star mutate=start_term` must differ from the stored pc, zc

BI commands: `star` at defaults, `zguess=0.95`, `zguess=1.0`; `starsteps rend=62`; `starcheck`; `jtablehash` of the six cases; `d lane=dd l=2 gammas=1,10,100`
and `d lane=f64 l=6 gammas=1,100` on the default star. Exit 0 when the check holds (for `mutated`: when the control fires), 1 when not, 2 on usage.
(c) and (e) of B0 are the helpers of #288 (`s3_steps.py`, `taylor_polar.py --only=`), run as the raw README of this folder says.
Python: ~/Source/negative-mass-venv314/bin/python.
"""
import argparse
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NR = os.path.abspath(os.path.join(HERE, "..", ".."))
RAWDIR = os.environ.get("RAWDIR", os.path.expanduser("~/Source/negative-mass-raw"))
sys.path.insert(0, NR)
import taylor_polar as tp  # noqa: E402

STORED_STEPS = os.path.join(RAWDIR, "I196-mac", "crate_star_steps.jsonl")
STORED_HASH = os.path.join(RAWDIR, "I288-negative-mass-sprite2", "C1b_hash_bh_default_bh_libtable_new.log")
CASES = [(l, 5e-4, 34.7) for l in (2, 3, 4, 5, 6)] + [(2, 1.5e-3, 24.6)]
TIMEKEYS = set(tp.TIMEKEYS) | {"time"}


def run(binpath, cmd, out=None, mutate=None, **kw):
    """the crate command; returns (exit code, parsed JSON records of stdout); stdout and stderr are kept in OUT.<cmd>.{out,err}"""
    args = [binpath, cmd] + [f"{k}={v}" for k, v in kw.items()]
    if mutate:
        args.append(f"mutate={mutate}")
    env = dict(os.environ, OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    p = subprocess.run(["nice", "-n", "19"] + args, capture_output=True, text=True, env=env, cwd=NR)
    if out:
        open(out + ".out", "w").write(p.stdout)
        open(out + ".err", "w").write(p.stderr + f"exit {p.returncode}\n")
    return p.returncode, [json.loads(x) for x in p.stdout.splitlines() if x.startswith("{")]


def blank(r):
    return {k: v for k, v in r.items() if k not in TIMEKEYS and not k.startswith("t_")}


def star_kw(rc_recs):
    s = rc_recs[0]
    return dict(tp.MODEL, pc=s["pc"], zc=s["zc"])


def cmd_stored(a):
    os.makedirs(a.out, exist_ok=True)
    stored = [json.loads(x) for x in open(STORED_STEPS)]
    rc, recs = run(a.bin, "star", os.path.join(a.out, "stored_star"))
    pc_ok = rc == 0 and recs[0]["pc"] == stored[0]["pc"]
    zc_ok = rc == 0 and recs[0]["zc"] == stored[0]["zc"]
    print(f"B0(a) star exit {rc}: pc {recs[0]['pc'] if recs else None} vs stored {stored[0]['pc']}: {'equal' if pc_ok else 'DIFFER'}; zc {recs[0]['zc'] if recs else None} vs stored {stored[0]['zc']}: {'equal' if zc_ok else 'DIFFER'}", flush=True)
    rc2, steps = run(a.bin, "starsteps", os.path.join(a.out, "stored_starsteps"), rend=62, **star_kw(recs))
    bad = [i for i, (x, y) in enumerate(zip(steps, stored)) if blank(x) != blank(y)]
    same = rc2 == 0 and len(steps) == len(stored) and not bad
    print(f"B0(b) starsteps exit {rc2}: {len(steps)} records against {len(stored)} stored, {len(bad)} differ" + (f" (first: record {bad[0]}, keys {sorted(k for k in set(steps[bad[0]]) | set(stored[bad[0]]) if steps[bad[0]].get(k) != stored[bad[0]].get(k))})" if bad else "") + f": {'equal' if same else 'DIFFER'}", flush=True)
    return 0 if pc_ok and zc_ok and same else 1


def cmd_mutated(a):
    os.makedirs(a.out, exist_ok=True)
    stored = [json.loads(x) for x in open(STORED_STEPS)]
    rc, recs = run(a.bin, "star", os.path.join(a.out, "stored_star_mut"), mutate="start_term")
    differs = rc == 0 and (recs[0]["pc"] != stored[0]["pc"] or recs[0]["zc"] != stored[0]["zc"])
    print(f"control star mutate=start_term exit {rc}: pc {recs[0]['pc'] if recs else None} (stored {stored[0]['pc']}), zc {recs[0]['zc'] if recs else None} (stored {stored[0]['zc']}): {'differs, the control fires' if differs else 'EQUAL, the control does not fire'}", flush=True)
    return 0 if differs else 1


def stored_hashes():
    out = {}
    for line in open(STORED_HASH):
        m = re.match(r"l = (\d+) \[([\d.e+-]+), ([\d.e+-]+)\]: steps \[(\d+).*?table hash \['([0-9a-f]+)'", line)
        if m:
            out[(int(m.group(1)), float(m.group(2)), float(m.group(3)))] = (int(m.group(4)), m.group(5))
    return out


def cmd_hashes(a):
    os.makedirs(a.out, exist_ok=True)
    rc, recs = run(a.bin, "star")
    kw = star_kw(recs)
    stored = stored_hashes()
    ok = len(stored) == len(CASES)
    for l, rmin, rmax in CASES:
        rc, rs = run(a.bin, "jtablehash", os.path.join(a.out, f"hash_l{l}_{rmin:g}_{rmax:g}"), l=l, rmin=rmin, rmax=rmax, **kw)
        head = rs[0]
        want = stored.get((l, rmin, rmax))
        good = rc == 0 and want is not None and (head["steps"], head["hash"]) == want
        ok &= good
        print(f"B0(d) l = {l} [{rmin:g}, {rmax:g}]: steps {head['steps']}, hash {head['hash']} vs stored {want}: {'equal' if good else 'DIFFER'}", flush=True)
    return 0 if ok else 1


def bi_commands(kw):
    cmds = [("star", dict()), ("star_zg095", dict(zguess=0.95)), ("star_zg100", dict(zguess=1.0)),
            ("starsteps", dict(rend=62, **kw)), ("starcheck", dict(r="1,5,20,40,60", **kw)),
            ("d_dd_l2", dict(lane="dd", l=2, r0=1e-3, rm=repr(tp.R_M["base"]), gammas="1,10,100", **kw)),
            ("d_f64_l6", dict(lane="f64", l=6, r0=1e-3, rm=repr(tp.R_M["base"]), gammas="1,100", **kw))]
    for l, rmin, rmax in CASES:
        cmds.append((f"jtablehash_l{l}_{rmin:g}_{rmax:g}", dict(l=l, rmin=rmin, rmax=rmax, **kw)))
    return cmds


def cmd_same(a):
    os.makedirs(a.out, exist_ok=True)
    rc, recs = run(a.base, "star", os.path.join(a.out, "kw"))
    kw = star_kw(recs)
    ok = True
    for name, args in bi_commands(kw):
        cmd = name.split("_")[0]
        rb, ob = run(a.base, cmd, os.path.join(a.out, "base_" + name), **args)
        rn, on = run(a.new, cmd, os.path.join(a.out, "new_" + name), mutate=a.mutate, **args)
        diff = [i for i, (x, y) in enumerate(zip(ob, on)) if blank(x) != blank(y)]
        same = rb == 0 and rn == 0 and len(ob) == len(on) and not diff and len(ob) > 0
        ok &= same
        print(f"BI {name}: exit {rb} and {rn}, {len(ob)} and {len(on)} records, {len(diff)} differ" + (f" (first: record {diff[0]}, keys {sorted(k for k in set(ob[diff[0]]) | set(on[diff[0]]) if ob[diff[0]].get(k) != on[diff[0]].get(k))})" if diff else "") + f": {'equal' if same else 'DIFFER'}", flush=True)
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("stored", "hashes", "mutated"):
        s = sub.add_parser(name)
        s.add_argument("bin")
        s.add_argument("--out", required=True)
    s = sub.add_parser("same")
    s.add_argument("base")
    s.add_argument("new")
    s.add_argument("--out", required=True)
    s.add_argument("--mutate", default=None)
    a = p.parse_args()
    return globals()["cmd_" + a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
