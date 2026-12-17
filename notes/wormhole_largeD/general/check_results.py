"""Checks that every log line quoted in RESULTS.md is a line of the committed log it names.

A quote in RESULTS.md is a fenced block directly under a line `Log: name.log` (a file of this directory, and for a csv
`Log: name.csv`). Each non-empty line of the block must occur in that file as a whole line (after stripping trailing
spaces) or, for a line ending in " ...", as the start of one. A quote may keep only the leading part of a long line by
ending with " ...". Exit 1 if a quoted line is not in its log, or a named log does not exist.

    python3 check_results.py [--mutate=digit|number]      (from notes/wormhole_largeD/general)

Second check: each number of five or more significant digits in the prose and tables of RESULTS.md (outside the fenced
blocks) must match a number of some other committed file of this directory, to the digits written (rounded or cut). A
line containing "(derived" is exempt: it names the quantity it was computed from. A line containing "(raw:" is
exempt too: its numbers come from a file of the raw repository that is not committed here (the left-out logs).

--mutate=digit changes the first digit of the first quoted line of each block; the check must then fail.
--mutate=number changes the last digit of the first number of the second check; the check must then fail.
"""
import bisect
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def blocks(text):
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        m = re.match(r"^Log: `?([\w.\-]+)`?\s*$", lines[i])
        if m and i + 1 < len(lines) and lines[i + 1].startswith("```"):
            j = i + 2
            body = []
            while j < len(lines) and not lines[j].startswith("```"):
                body.append(lines[j])
                j += 1
            yield m.group(1), i + 1, body
            i = j
        i += 1


def mutate(line):
    return re.sub(r"\d", lambda m: str((int(m.group()) + 1) % 10), line, count=1)


NUM = re.compile(r"(?<![\w.])[-+]?\d+\.\d{4,}(?:e[-+]?\d+)?|(?<![\w.])\d(?:\.\d+)?e[-+]?\d+")


def corpus():
    vals = []
    for name in os.listdir(HERE):
        if name in ("RESULTS.md", "check_results.py") or not os.path.isfile(os.path.join(HERE, name)):
            continue
        if name.endswith((".pyc", ".md")) and name != "README.md":
            continue
        vals += [float(m) for m in re.findall(r"\d+\.?\d*(?:[eE][-+]?\d+)?", open(os.path.join(HERE, name),
                                                                                         errors="ignore").read())]
    return sorted(vals)


def prose(text):
    fence = False
    for k, line in enumerate(text.splitlines(), 1):
        if line.startswith("```"):
            fence = not fence
        elif not fence and "(derived" not in line and "(raw:" not in line:
            yield k, line


def number_check(text, mut):
    vals = corpus()
    bad, n = [], 0
    for k, line in prose(text):
        for m in NUM.finditer(re.sub(r"arXiv:\d{4}\.\d{4,5}", "", line)):
            tok = m.group().lstrip("+-")
            if mut and n == 0:
                tok = tok[:-1] + str((int(tok[-1]) + 1) % 10)
            n += 1
            x = float(tok)
            dec = len(tok.split("e")[0].split(".")[1]) if "." in tok.split("e")[0] else 0
            if "e" in tok:
                tol = abs(x) * 10 ** -(dec + 0.3)
            else:
                tol = 0.51 * 10 ** -dec
            i = bisect.bisect_left(vals, x - tol)
            if not (i < len(vals) and vals[i] <= x + tol):
                bad.append(f"RESULTS.md line {k}: number {tok} is in no committed file")
    return n, bad


def main():
    mut = "--mutate=digit" in sys.argv
    bad, nq = [], 0
    text = open(os.path.join(HERE, "RESULTS.md")).read()
    nn, nbad = number_check(text, "--mutate=number" in sys.argv)
    bad += nbad
    for name, ln, body in blocks(text):
        path = os.path.join(HERE, name)
        if not os.path.exists(path):
            bad.append(f"RESULTS.md line {ln}: no such log {name}")
            continue
        have = [x.rstrip() for x in open(path).read().splitlines()]
        for k, q in enumerate(x.rstrip() for x in body if x.strip()):
            if mut and k == 0:
                q = mutate(q)
            nq += 1
            ok = q in have if not q.endswith(" ...") else any(h.startswith(q[:-4]) for h in have)
            if not ok:
                bad.append(f"RESULTS.md line {ln}: not in {name}: {q[:90]}")
    print(f"{nq} quoted lines and {nn} numbers in the prose checked")
    if (nq == 0 and "--mutate=digit" in sys.argv) or (nn == 0 and "--mutate=number" in sys.argv):
        bad.append("the mutation had nothing to change")
    for b in bad:
        print("FAIL:", b)
    print("PASS" if not bad else f"FAIL: {len(bad)} quoted lines")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
