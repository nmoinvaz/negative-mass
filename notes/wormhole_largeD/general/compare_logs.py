"""Compare two text logs number by number: python3 compare_logs.py NEW OLD [--skip=REGEX ...]
Lines matching a --skip regex (times, exit lines) are dropped from both. --floor=F: a difference is divided by
max(|a|, |b|, F), so two numbers that are both rounding noise below F count as equal (default F = 0). Prints the line count, the number of numeric
tokens, the largest relative difference (and its line), and the lines whose non-numeric text differs.
Exit 1 if the layouts differ."""
import re
import sys

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def load(path, skips):
    out = []
    for ln in open(path).read().splitlines():
        if any(re.search(s, ln) for s in skips):
            continue
        out.append(ln)
    return out


def main():
    paths = [a for a in sys.argv[1:] if not a.startswith("--")]
    floor = next((float(a[8:]) for a in sys.argv[1:] if a.startswith("--floor=")), 0.0)
    skips = [a[7:] for a in sys.argv[1:] if a.startswith("--skip=")] + [r"^exit \d+"]
    a, b = load(paths[0], skips), load(paths[1], skips)
    bad = []
    if len(a) != len(b):
        bad.append(f"line counts differ: {len(a)} vs {len(b)}")
    worst, where, ntok = 0.0, None, 0
    for i, (x, y) in enumerate(zip(a, b), 1):
        if NUM.sub("#", x) != NUM.sub("#", y):
            bad.append(f"line {i} text differs: {x[:70]!r} vs {y[:70]!r}")
            continue
        for u, v in zip(NUM.findall(x), NUM.findall(y)):
            ntok += 1
            fu, fv = float(u), float(v)
            den = max(abs(fu), abs(fv), floor)
            r = abs(fu - fv) / den if den > 0 else 0.0
            if r > worst:
                worst, where = r, (i, u, v)
    print(f"{len(a)} lines, {ntok} numbers; largest relative difference {worst:.1e}"
          + (f" at line {where[0]}: {where[1]} vs {where[2]}" if where else ""))
    for m in bad:
        print("DIFFERENT LAYOUT:", m)
    sys.exit(1 if bad else 0)


main()
