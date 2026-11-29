#!/usr/bin/env python3
"""Digest tables of #215: the printed digests of multishoot's implicit, plane and plane_complex suites and the
fingerprint of multisolver's locate suite, before and after the scalar trait, on the default and the portable backend.

    python3 notes/library/scalar_trait_tables.py [--mutate] [RAW_DIR]
                                                (from the repository root; RAW_DIR defaults to
                                                 ../negative-mass-raw/I215-mac)

Reads before_*/after_* logs of RAW_DIR (the nocapture output of `cargo test --release`), prints one markdown table per
backend and exits 1 if any digest differs or a log is missing or has a nonzero exit. --mutate changes the last digit
of one after-digest of each table, and the script must then exit 1.
"""
import os
import re
import sys

ARGS = [a for a in sys.argv[1:] if a != "--mutate"]
MUTATE = "--mutate" in sys.argv[1:]
RAW = ARGS[0] if ARGS else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..",
                                                         "negative-mass-raw", "I215-mac")
HEX = r"[0-9a-f]{16}"


def read(name):
    path = os.path.join(RAW, name + ".log")
    if not os.path.exists(path):
        sys.exit(f"missing log {path}")
    text = open(path).read()
    if not re.search(r"^exit 0$", text, re.M):
        sys.exit(f"{name}: exit not 0")
    return text


def multishoot_digests(text):
    """key -> digest, from the implicit digest lines and the plane lines"""
    out = {}
    for m in re.finditer(rf"^(digest(?:-full)?) (\w+) ({HEX})$", text, re.M):
        out[f"implicit {m.group(1)} {m.group(2)}"] = m.group(3)
    for m in re.finditer(rf"^(P\w+(?:\([^)]*\))? \w+): .*digest ({HEX})$", text, re.M):
        out[f"plane {m.group(1)}"] = m.group(2)
    for m in re.finditer(rf"^(P1c f = 0 \w+): complex digest ({HEX}), real digest ({HEX}),", text, re.M):
        out[f"plane_complex {m.group(1)} complex"] = m.group(2)
        out[f"plane_complex {m.group(1)} real"] = m.group(3)
    return out


def counts(text):
    p = sum(int(m.group(1)) for m in re.finditer(r"test result: ok\. (\d+) passed", text))
    f = sum(int(m.group(1)) for m in re.finditer(r"; (\d+) failed", text))
    return p, f


bad = 0
for backend in ("default", "portable"):
    b = read(f"before_multishoot_{backend}_digests")
    a = read(f"after_multishoot_{backend}_digests")
    db, da = multishoot_digests(b), multishoot_digests(a)
    if MUTATE:
        k0 = sorted(da)[0]
        da[k0] = da[k0][:-1] + ("0" if da[k0][-1] != "0" else "1")
    print(f"### multishoot, {backend} backend: {len(da)} printed digests, tests passed {counts(b)[0]} before and "
          f"{counts(a)[0]} after, failed {counts(b)[1]} and {counts(a)[1]}\n")
    print("| digest | before | after | equal |\n|---|---|---|---|")
    for k in sorted(set(db) | set(da)):
        same = db.get(k) == da.get(k) and k in db
        bad += not same
        print(f"| {k} | {db.get(k, '-')} | {da.get(k, '-')} | {'yes' if same else 'NO'} |")
    bad += counts(a)[1] + counts(b)[1]
    print()

print("### multisolver, locate suite\n")
print("| backend | tests passed before | after | fingerprint before | after | equal |\n|---|---|---|---|---|---|")
for backend in ("default", "portable"):
    b = read(f"before_multisolver_{backend}_locate")
    a = read(f"after_multisolver_{backend}_locate")
    fb = re.search(r"fingerprint (0x[0-9a-f]+)", b).group(1)
    fa = re.search(r"fingerprint (0x[0-9a-f]+)", a).group(1)
    if MUTATE:
        fa = fa[:-1] + ("0" if fa[-1] != "0" else "1")
    same = fb == fa
    bad += (not same) + counts(a)[1] + counts(b)[1]
    print(f"| {backend} | {counts(b)[0]} | {counts(a)[0]} | {fb} | {fa} | {'yes' if same else 'NO'} |")
sys.exit(1 if bad else 0)
