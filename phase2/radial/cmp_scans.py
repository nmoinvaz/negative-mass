#!/usr/bin/env python3
"""Compare the roots of two radial scan outputs row by row: a stored table against a rerun on a denser root grid.

    python cmp_scans.py STORED RERUN [--rtol=2e-5] [--selftest]

Reads, by content:
  - scan_canonical.py logs   eps=+1 w=0.9200 ... sigma2=['2.375952e-03']           row key: eps, w
  - strongfield.py logs      eps=+1 alpha_c=0.9000 ... sigma2=['2.2482e-02', ...]   row key: eps, alpha_c
  - crossing.py logs         0.92300 +0.008067233 0.007812705 +1.160859e-03        row key: w (lowest root only)
  - scan_canonical.py json   [{"w": ..., "roots": [[x, ok], ...]}, ...]             row key: w
A row agrees when both list the same number of roots, with the same '?' flags (json: ok false), each within
max(rtol |x|, one rounding step of the printed digits). The default 2e-5 is cmp_lowscan.py's rule, which allows a
rounding step in a 6th printed digit; the rounding term covers the logs that print 5 digits.
Also printed: every row whose lowest root changes sign, and for crossing.py logs the fitted zeros of dM/dw, dN/dw
and sigma^2 in both files.
Exit 1 if a row is missing from either file or any row disagrees.
--selftest drops the lowest root of RERUN's first row that has one, and requires the check to fail on it.
"""
import json
import re
import sys

SCAN = re.compile(r"eps=([+-]\d) (w|alpha_c)=([\d.]+) .*sigma2=\[([^\]]*)\]")
CROSS = re.compile(r"^(\d\.\d+) ([+-]\d\.\d+) (\d\.\d+) ([+-]\d\.\d+e[+-]\d+)\s*$")
CROSS_SUM = re.compile(r"^eps=([+-]\d): dM/dw=0 at w=\[([^\]]*)\], dN/dw=0 at w=\[([^\]]*)\], sigma\^2=0 at w=\[([^\]]*)\]")


def step(text):
    """One unit in the last printed digit of a number written in e or f form."""
    mant, _, exp = text.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** (-dec) * 10.0 ** (int(exp) if exp else 0)


def read(path):
    """rows: key -> list of (value, flagged, printing step); summary: crossing.py's fitted zeros, if any."""
    text = open(path, encoding="utf-8", errors="replace").read()
    rows, summary = {}, None
    if text.lstrip().startswith("["):
        for r in json.loads(text):
            rows[("w", f"{r['w']:.6f}")] = [(float(x), not ok, 0.0) for x, ok in r["roots"]]
        return rows, summary
    for line in text.splitlines():
        m = SCAN.match(line)
        if m:
            roots = []
            for t in re.findall(r"'([^']*)'", m.group(4)):
                roots.append((float(t.rstrip("?")), t.endswith("?"), step(t.rstrip("?"))))
            rows[(m.group(1), m.group(2), m.group(3))] = roots
            continue
        m = CROSS.match(line)
        if m:
            rows[("w", m.group(1))] = [(float(m.group(4)), False, step(m.group(4)))]
            continue
        m = CROSS_SUM.match(line)
        if m:
            summary = dict(eps=m.group(1), wM=m.group(2), wN=m.group(3), wS=m.group(4))
    return rows, summary


def sortkey(k):
    return tuple(float(x) if re.fullmatch(r"[\d.]+", x) else x for x in k)


def compare(a, b, rtol):
    bad, flips = [], []
    for key in sorted(set(a) | set(b), key=sortkey):
        name = " ".join(key)
        if key not in a or key not in b:
            bad.append(f"{name}: only in {'STORED' if key in a else 'RERUN'}")
            continue
        ra, rb = a[key], b[key]
        same = len(ra) == len(rb) and all(
            fa == fb and abs(xa - xb) <= max(rtol * abs(xb), 0.5 * (sa + sb)) for (xa, fa, sa), (xb, fb, sb) in zip(ra, rb))
        if not same:
            bad.append(f"{name}: stored {[x for x, _, _ in ra]}, rerun {[x for x, _, _ in rb]}")
        if ra and rb and (ra[0][0] < 0) != (rb[0][0] < 0):
            flips.append(f"{name}: lowest root stored {ra[0][0]:+.6e}, rerun {rb[0][0]:+.6e}")
    return bad, flips


def main():
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    opts = dict(x[2:].split("=", 1) if "=" in x else (x[2:], "1") for x in sys.argv[1:] if x.startswith("--"))
    rtol = float(opts.get("rtol", 2e-5))
    (a, sa), (b, sb) = read(args[0]), read(args[1])
    if not a or not b:
        print(f"FAIL: no rows in {'STORED' if not a else 'RERUN'}")
        sys.exit(1)
    if "selftest" in opts:
        bent = dict(b)
        k = next(k for k in sorted(bent, key=sortkey) if bent[k])
        bent[k] = bent[k][1:]
        fired = bool(compare(a, bent, rtol)[0])
        print(f"selftest (lowest root of {' '.join(k)} dropped): {'FIRED' if fired else 'DID NOT FIRE'}")
        if not fired:
            sys.exit(1)
    bad, flips = compare(a, b, rtol)
    print(f"{'PASS' if not bad else 'FAIL'}: {len(set(a) | set(b))} rows, {len(bad)} disagree, rtol {rtol:.0e}")
    for line in bad:
        print("  " + line)
    print(f"lowest root changes sign in {len(flips)} rows")
    for line in flips:
        print("  " + line)
    if sa or sb:
        for q in ("wM", "wN", "wS"):
            print(f"crossing {q}: stored [{(sa or {}).get(q)}], rerun [{(sb or {}).get(q)}]")
    sys.exit(0 if not bad else 1)


if __name__ == "__main__":
    main()
