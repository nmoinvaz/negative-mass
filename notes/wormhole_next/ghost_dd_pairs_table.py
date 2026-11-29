#!/usr/bin/env python3
"""Issue #486: the table of the runs of record, from the raw folder I486-mac (pairs.jsonl, refine.jsonl) and #350's stored counts (I350-mac, read only).

    cd notes/wormhole_next && python3 ghost_dd_pairs_table.py [--raw=DIR] [--raw350=DIR] > ghost_dd_pairs_output.txt

One line per criterion of RAW/README.md section 5 and 8 (PASS or FAIL); the located zeros; the accounting. Exits 1 if a criterion fails or a record is missing."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
args = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = args.get("raw", os.path.join(SRC, "negative-mass-raw", "I486-mac"))
RAW350 = args.get("raw350", os.path.join(SRC, "negative-mass-raw", "I350-mac"))
C = os.path.join(RAW, "counts")
# (D, l, aL, #350's line zeros, #350's stored N at M 64, at M 32 (None: not run))
TARGETS = [(5, 1, 0.08, [-1.0095223058198, -1.9283364989936], 4, None),
           (6, 1, 0.30, [-1.0023984723947, -1.9541094600971], 4, 4),
           (6, 2, 0.30, [-2.0091659889236], 3, 3),
           (10, 2, 0.2593, [-1.9999913964834], 3, 3)]
rows, fails = [], [0]


def jl(path):
    return [json.loads(x) for x in open(path)] if os.path.exists(path) else []


def say(ok, name, detail):
    rows.append(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")
    fails[0] += 0 if ok else 1


def pick(recs, tag, plain=False, planted=False, mutated=None):
    out = [r for r in recs if r["tag"] == tag and ((r["mutate"] is None) == (mutated is None))
           and (bool(r["plants"]) == planted)]
    if mutated is not None:
        out = [r for r in out if r["mutate"] == mutated]
    return out[-1] if out else None


pairs, refs = jl(os.path.join(C, "pairs.jsonl")), jl(os.path.join(C, "refine.jsonl"))
stored = {r["tag"]: r["boxes"] for r in jl(os.path.join(RAW350, "counts", "results.jsonl"))}
zeros_out = []
for D, l, aL, lines350, n64, n32 in TARGETS:
    key = f"D{D} l{l}"
    tag = f"loc_D{D}_M32_l{l}"
    ctl, plain = pick(pairs, tag, planted=True), pick(pairs, tag)
    # the planted control (P1-P7 with P3)
    if ctl is None:
        say(False, f"{key} control", "no planted record")
    else:
        for name, ok, detail in ctl["checks"]:
            say(ok, f"{key} planted {name}", detail)
    if plain is None:
        say(False, f"{key} plain", "no plain record")
        continue
    for name, ok, detail in plain["checks"]:
        say(ok, f"{key} M32 {name}", detail)
    sm = plain["summary"]
    # the M 64 chain
    ref = [r for r in refs if r["tag"] == f"ref_D{D}_M64_l{l}" and r["mutate"] is None]
    ref = ref[-1] if ref else None
    if ref is None:
        say(False, f"{key} M64 chain", "no refine record")
    else:
        for name, ok, detail in ref["checks"]:
            say(ok, f"{key} M64 {name}", detail)
    # A1: accounted at M 32
    nl, npair = len(sm["line"]), sm["npairs"]
    exp32 = ([n32] if n32 is not None else [])
    say(plain["N"] == n64 == nl + 2 * npair and all(plain["N"] == e for e in exp32), f"{key} A1 accounted at M 32",
        f"N = {plain['N']} (this run) = stored N at M 64 {n64}" + (f" = stored N at M 32 {n32}" if n32 is not None else " (no stored M 32 count)")
        + f" = {nl} on the line + 2 x {npair} pairs")
    # A2: accounted at M 64 (the stored count, the two polished zeros inside the box)
    if ref is not None:
        om = ref["omega"]
        inside = [(-2.5 < z[0] < aL and om / 2 < z[1] < 1.5 * om) for z in ref["zeros"]]
        say(len(ref["zeros"]) == 2 and all(inside) and n64 == len(lines350) + len(ref["zeros"]), f"{key} A2 accounted at M 64",
            f"stored N at M 64 = {n64} = {len(lines350)} line zeros of #350 + {len(ref['zeros'])} polished zeros, all inside the box: {inside}")
        for z0, z in zip(ref["start"], ref["zeros"]):
            zeros_out.append((D, l, z0, z, om))
    else:
        say(False, f"{key} A2 accounted at M 64", "no refine record")
    # mutated reruns on the real determinant
    for r in pairs:
        if r["tag"] == tag and r["mutate"] is not None and r["plants"] and r["D"] == D and r["ell"] == l:
            say(not all(c[1] for c in r["checks"]), f"{key} mutation {r['mutate']} fires", "; ".join(f"{c[0]} {'ok' if c[1] else 'FAIL'}" for c in r["checks"]))
# supplementary (README 8.5): the D = 5, l = 1 box at M 32 and kt = 60
k60 = pick(pairs, "loc_D5_M32_l1_kt60")
k36 = pick(pairs, "loc_D5_M32_l1")
if k60 is None:
    say(False, "D5 l1 kt60 box", "no plain kt 60 record")
else:
    for name, ok, detail in k60["checks"]:
        say(ok, f"D5 l1 M32 kt60 {name}", detail)
    if k36 is not None:
        zs60 = [complex(*z) for z in k60["summary"]["lower"] + k60["summary"]["upper"]]
        zs36 = [complex(*z) for z in k36["summary"]["lower"] + k36["summary"]["upper"]]
        d = [min(abs(z - w) for w in zs36) for z in zs60]
        say(len(zs60) == 2 and all(x <= 1e-9 for x in d), "D5 l1 M32 kt60 pair equals the kt 36 pair",
            f"distances {', '.join(f'{x:.1e}' for x in d)} (limit 1e-9); the kt 36 record has {len(zs36)} off-line zeros, the kt 60 record {len(zs60)}")
print("\n".join(rows))
print("\nlocated zeros (the member with Im < omega; its image is conj(z) + 2 i omega):")
print(f"{'D':>3} {'l':>2}  {'z at M 32':>34}  {'z at M 64':>34}  {'|M32 - M64|':>11}  {'image at M 64':>34}")
for D, l, z0, z, om in zeros_out:
    lo = z[1] < om
    z0c, zc = complex(*z0), complex(*z)
    img = complex(zc.real, 2 * om - zc.imag)
    print(f"{D:>3} {l:>2}  {z0c.real:+.12f}{z0c.imag:+.12f}i  {zc.real:+.13f}{zc.imag:+.13f}i  {abs(zc - z0c):11.2e}  {img.real:+.13f}{img.imag:+.13f}i" if lo else
          f"{D:>3} {l:>2}  {z0c.real:+.12f}{z0c.imag:+.12f}i  {zc.real:+.13f}{zc.imag:+.13f}i  {abs(zc - z0c):11.2e}  (the image member)")
print(f"\n{sum(r.startswith('PASS') for r in rows)} PASS, {fails[0]} FAIL")
sys.exit(1 if fails[0] else 0)
